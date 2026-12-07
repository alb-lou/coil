// Coil DSP core - plain C++ (no JUCE), so it can be unit-tested.
// Structure: dispersive-allpass-chain waveguide loops (the standard physical-modelling approach
// to spring reverb, after Parker / Abel et al.), driven by a saturating "amp" stage.
// All models are original voicings built from published spring-reverb behaviour.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace spr
{
constexpr double kPi = 3.14159265358979323846;
inline double dbToLin (double db) { return std::pow (10.0, db / 20.0); }
inline double linToDb (double l)  { return 20.0 * std::log10 (std::max (l, 1e-12)); }

struct Biquad
{
    double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0, z1 = 0, z2 = 0;
    void reset() { z1 = z2 = 0; }
    inline double process (double x)
    {
        const double y = b0 * x + z1;
        z1 = b1 * x - a1 * y + z2;
        z2 = b2 * x - a2 * y;
        return y;
    }
    void set (double B0, double B1, double B2, double A0, double A1, double A2)
    { b0 = B0 / A0; b1 = B1 / A0; b2 = B2 / A0; a1 = A1 / A0; a2 = A2 / A0; }
    void lowpass (double fs, double f, double q = 0.70710678)
    {
        f = std::min (f, 0.49 * fs);
        const double w = 2 * kPi * f / fs, c = std::cos (w), al = std::sin (w) / (2 * q);
        set ((1 - c) / 2, 1 - c, (1 - c) / 2, 1 + al, -2 * c, 1 - al);
    }
    void highpass (double fs, double f, double q = 0.70710678)
    {
        f = std::min (f, 0.49 * fs);
        const double w = 2 * kPi * f / fs, c = std::cos (w), al = std::sin (w) / (2 * q);
        set ((1 + c) / 2, -(1 + c), (1 + c) / 2, 1 + al, -2 * c, 1 - al);
    }
    void bandpass (double fs, double f, double q)
    {
        f = std::min (f, 0.49 * fs);
        const double w = 2 * kPi * f / fs, c = std::cos (w), al = std::sin (w) / (2 * q);
        set (al, 0, -al, 1 + al, -2 * c, 1 - al);
    }
    void onePoleLP (double fs, double f)
    { f = std::min (f, 0.49 * fs); const double K = std::tan (kPi * f / fs); set (K, K, 0, 1 + K, K - 1, 0); }
    void onePoleHP (double fs, double f)
    { f = std::min (f, 0.49 * fs); const double K = std::tan (kPi * f / fs); set (1, -1, 0, 1 + K, K - 1, 0); }
    void lowShelf (double fs, double f, double gDb, double q = 0.70710678)
    {
        f = std::min (f, 0.49 * fs);
        const double A = std::pow (10.0, gDb / 40), w = 2 * kPi * f / fs, c = std::cos (w);
        const double al = std::sin (w) / (2 * q), sq = 2 * std::sqrt (A) * al;
        set (A * ((A + 1) - (A - 1) * c + sq), 2 * A * ((A - 1) - (A + 1) * c), A * ((A + 1) - (A - 1) * c - sq),
             (A + 1) + (A - 1) * c + sq, -2 * ((A - 1) + (A + 1) * c), (A + 1) + (A - 1) * c - sq);
    }
    void highShelf (double fs, double f, double gDb, double q = 0.70710678)
    {
        f = std::min (f, 0.49 * fs);
        const double A = std::pow (10.0, gDb / 40), w = 2 * kPi * f / fs, c = std::cos (w);
        const double al = std::sin (w) / (2 * q), sq = 2 * std::sqrt (A) * al;
        set (A * ((A + 1) + (A - 1) * c + sq), -2 * A * ((A - 1) + (A + 1) * c), A * ((A + 1) + (A - 1) * c - sq),
             (A + 1) - (A - 1) * c + sq, 2 * ((A - 1) - (A + 1) * c), (A + 1) - (A - 1) * c - sq);
    }
    void peaking (double fs, double f, double gDb, double q)
    {
        f = std::min (f, 0.49 * fs);
        const double A = std::pow (10.0, gDb / 40), w = 2 * kPi * f / fs, c = std::cos (w), al = std::sin (w) / (2 * q);
        set (1 + al * A, -2 * c, 1 - al * A, 1 + al / A, -2 * c, 1 - al / A);
    }
};

// Cascade of first-order allpass sections H(z) = (a + z^-1) / (1 + a z^-1).
// With a < 0 low frequencies are delayed more than highs -> the falling "chirp" of a spring.
// Per-section DC group delay is tau = (1 - a) / (1 + a) samples.
// With spread > 0 the sections get a geometric spread of tau (same total delay), which stretches
// the dispersion down into the low mids instead of leaving them as clean, comb-forming echoes.
struct AllpassChain
{
    std::vector<double> av, st;
    int K = 0;
    double spread = 0, lastTau = -1;
    void init (int maxSections, double spreadLog = 0.0)
    { st.assign ((size_t) maxSections, 0.0); av.assign ((size_t) maxSections, -0.7); K = maxSections; spread = spreadLog; lastTau = -1; }
    void setSections (int k)
    { if (k != K) { K = std::min (k, (int) st.size()); std::fill (st.begin(), st.end(), 0.0); lastTau = -1; } }
    void setSpread (double sp) { if (std::fabs (sp - spread) > 1e-9) { spread = sp; lastTau = -1; } }
    void setTau (double tau)
    {
        if (std::fabs (tau - lastTau) < 1e-9) return;
        lastTau = tau;
        if (spread <= 0.0 || K < 3 || tau <= 1.5)
        { const double a = (1.0 - tau) / (1.0 + tau); for (int k = 0; k < K; ++k) av[(size_t) k] = a; return; }
        double sum = 0;
        for (int k = 0; k < K; ++k) { av[(size_t) k] = std::exp (spread * ((double) k / (K - 1) - 0.5)); sum += av[(size_t) k]; }
        double ex = 0;
        for (int k = 0; k < K; ++k) { av[(size_t) k] = std::max (1.0, tau * av[(size_t) k] * K / sum); ex += av[(size_t) k] - 1.0; }
        const double c = K * (tau - 1.0) / std::max (ex, 1e-9);     // keep every section at tau >= 1 (a <= 0), total delay K*tau
        for (int k = 0; k < K; ++k) { const double t = 1.0 + c * (av[(size_t) k] - 1.0); av[(size_t) k] = (1.0 - t) / (1.0 + t); }
    }
    void reset() { std::fill (st.begin(), st.end(), 0.0); }
    inline double process (double y)
    {
        for (int k = 0; k < K; ++k)
        {
            const double aa = av[(size_t) k];
            const double o = aa * y + st[(size_t) k];
            st[(size_t) k] = y - aa * o;
            y = o;
        }
        return y;
    }
};

// Schroeder allpass diffuser: smears echoes in time at every frequency
struct Diffuser
{
    std::vector<float> buf; int idx = 0; float g = 0.6f;
    void init (int len, float gain) { buf.assign ((size_t) std::max (len, 2), 0.0f); idx = 0; g = gain; }
    void reset() { std::fill (buf.begin(), buf.end(), 0.0f); }
    int length() const { return (int) buf.size(); }
    void setGain (double gg) { g = (float) gg; }
    inline double process (double x)
    {
        const double d = buf[(size_t) idx], w = x + g * d;
        buf[(size_t) idx] = (float) w;
        if (++idx >= (int) buf.size()) idx = 0;
        return -g * w + d;
    }
};

// Voicing of each spring tank. Names are descriptive, not product names.
struct Model
{
    const char* name;
    double loopMs;       // round-trip time of the first spring
    int    sections;     // dispersive sections per spring
    double tau;          // mean per-section DC delay (samples @ 48 kHz) = amount of chirp
    double decayScale;   // multiplies the Decay control
    double dampHz;       // high-frequency damping inside the loop
    double hpHz;         // low cut inside the loop
    double inLoHz, inHiHz; // transducer band-limit on the way in
    double boing;        // strength of the transient "boing" branch
    double driveBase;    // built-in amp drive (0..1)
    double hiScale;      // scales the high-frequency damping rate
    double trim;         // output level trim
};

inline const Model kModels[4] = {
    //  name       loop  K    tau  decay  lpHz   hp   inLo inHi boing drive hiScale trim
    { "Vintage",   38,  90,  8.0, 1.00, 12000,  45, 120, 3900, 1.00, 0.00, 1.00, 1.0 },
    { "Keys",      24,  60,  4.3, 0.80, 15000,  55, 160, 4800, 0.70, 0.00, 0.60, 1.0 },
    { "Hi-Gain",   46, 110,  9.0, 1.25,  9000,  45, 100, 3000, 1.30, 0.20, 1.50, 1.0 },
    { "Studio",    31,  75,  5.8, 0.95, 14000,  50, 110, 4500, 0.55, 0.00, 0.80, 1.0 },
};
constexpr int kNumModels = 4;
constexpr int kMaxSections = 128;

// Tunables. The loop damping only removes highs, so without a low-mid shelf cut the low mids ring for the
// whole decay time with very narrow resonances. The shelf cut inside each loop is scaled by loop time
// (a fixed extra dB/second) so the low mids decay faster.
struct Tuning { double lowShelfHz = 700.0; };
inline const Tuning kTune {};

// "Lab" controls: every suspect for the ringy / comb-like tail, adjustable while listening.
struct Lab
{
    double mod = 3.0;        // slow delay modulation depth (samples @ 48k)
    double diffusion = 0.6;  // in-loop Schroeder allpass gain (0 = off)
    double lowRate = 0.0;    // extra low-mid damping (dB per second) - off: the reference decays longest in the lows
    double hiRate = 7.0;     // extra high-frequency damping (dB per second above the corner), the main tone-of-decay control
    double hiCorner = 2500.0;// corner of that damping (Hz)
    double coupling = 0.0;   // feedback mixing angle between springs of a side (rad; 0 = independent)
    double spread = 3.0;     // spread of dispersion across the chain (log range; 0 = uniform)
    double early = 1.0;      // level of the direct (feed-forward) chirp path
    double earlyTau = 12.0;  // length of that early chirp (per-section delay, samples @ 48k)
    double earlyDiff = 0.85; // diffusion that smears the early burst over ~20 ms
    double loopGain = 1.0;   // level of the spring loops relative to the early burst
    double decayComp = 1.06; // calibration of the Decay knob
    double inLoScale = 1.0, inHiScale = 1.0;  // scale the model's input band-limit corners
    double driveMaxDb = 6.5; // gain at Drive = 100% (clean gain, soft knee only on loud peaks)
    int    springs = 4;      // active springs per side (1..4)
};

constexpr int kLinesPerSide = 4;
constexpr int kNumLines = 2 * kLinesPerSide;

// One spring: a delay line feeding a dispersive chain and two diffusers, damping, and back into the delay.
class SpringLine
{
public:
    void prepare (double fsIn, int seed)
    {
        fs = fsIn;
        int n = 1; while (n < (int) (fs * 0.35)) n <<= 1;
        buf.assign ((size_t) n, 0.0f); mask = n - 1; wp = 0;
        chain.init (kMaxSections, 3.0);
        const double k = fs / 48000.0, v = 1.0 + 0.11 * seed;      // each line gets different diffuser lengths
        diff1.init ((int) std::round (71 * k * v), 0.6f); diff2.init ((int) std::round (197 * k * v), 0.55f);
        slew = 1.0 - std::exp (-1.0 / (0.08 * fs));
        slewTau = 1.0 - std::exp (-16.0 / (0.08 * fs));
        lfoPhase = 0.9 * seed; lfoInc = 2 * kPi * (0.41 + 0.17 * seed) / fs;
        lp.reset(); hp.reset(); loShelf.reset(); hiShelf.reset(); first = true;
    }
    void setSections (int k) { chain.setSections (k); }
    void setSpread (double sp) { chain.setSpread (sp); }
    void setDiffusion (double gg) { diff1.setGain (gg); diff2.setGain (gg * 0.92); }
    void setTarget (double totalLoopSamples, double tau, double t60, double dampHz, double hpHz, double lfoDepthSamples, double lowRate, double hiRate, double hiCorner)
    {
        tauTarget = tau;
        const double fixedDelay = chain.K * tau + diff1.length() + diff2.length();
        delayTarget = std::max (totalLoopSamples - fixedDelay, 24.0);
        const double actual = delayTarget + fixedDelay;
        g = std::pow (10.0, -3.0 * (actual / fs) / std::max (t60, 0.05));
        g = std::min (g, 0.9995);
        norm = std::sqrt (std::max (1.0 - g * g, 1e-4));
        lp.onePoleLP (fs, dampHz); hp.onePoleHP (fs, hpHz);
        loShelf.lowShelf (fs, kTune.lowShelfHz, -std::min (lowRate * actual / fs, 12.0));
        hiShelf.highShelf (fs, hiCorner, -std::min (hiRate * actual / fs, 24.0), 0.6);
        lfoDepth = lfoDepthSamples;
        if (first) { delay = delayTarget; tauCur = tau; chain.setTau (tauCur); first = false; }
    }
    // Phase 1: read the delay line and run the loop filters. Returns the loop signal (before feedback gain).
    inline double readOut()
    {
        delay += slew * (delayTarget - delay);
        if ((++sub & 15) == 0) { tauCur += slewTau * (tauTarget - tauCur); chain.setTau (tauCur); }
        lfoPhase += lfoInc; if (lfoPhase > 2 * kPi) lfoPhase -= 2 * kPi;
        const double d = delay + lfoDepth * std::sin (lfoPhase);
        const double rp = (double) wp - d;
        const long long ir = (long long) std::floor (rp);
        const double fr = rp - (double) ir;
        const double s0 = buf[(size_t) (ir & mask)], s1 = buf[(size_t) ((ir + 1) & mask)];
        double y = s0 + fr * (s1 - s0);
        y = chain.process (y);
        y = diff2.process (diff1.process (y));
        y = lp.process (y);
        y = hp.process (y);
        y = loShelf.process (y);
        y = hiShelf.process (y);
        return y;
    }
    // Phase 2: write input plus the (already mixed) feedback into the delay line.
    inline void writeIn (double in, double mixedFeedback)
    {
        buf[(size_t) (wp & mask)] = (float) (in + g * mixedFeedback);
        wp = (wp + 1) & mask;
    }
    double outputNorm() const { return norm; }
    void reset() { std::fill (buf.begin(), buf.end(), 0.0f); chain.reset(); diff1.reset(); diff2.reset(); lp.reset(); hp.reset(); loShelf.reset(); hiShelf.reset(); }

private:
    double fs = 48000, g = 0.9, norm = 0.4, delay = 1000, delayTarget = 1000, slew = 0.001, slewTau = 0.01;
    double tauCur = 8, tauTarget = 8, lfoPhase = 0, lfoInc = 0, lfoDepth = 0;
    std::vector<float> buf; int mask = 0; long long wp = 0; unsigned sub = 0; bool first = true;
    AllpassChain chain; Diffuser diff1, diff2; Biquad lp, hp, loShelf, hiShelf;
};

// Drive stage: clean gain with a soft knee, so a tone passes untouched while loud peaks saturate.
struct DriveStage
{
    double g = 1.0, knee = 0.45;
    void set (double drive01, double maxDb) { g = dbToLin (drive01 * maxDb); }
    inline float process (float x) const
    {
        const double v = g * (double) x, a = std::fabs (v);
        if (a <= knee) return (float) v;
        const double y = knee + (1.0 - knee) * std::tanh ((a - knee) / (1.0 - knee));
        return (float) (v < 0 ? -y : y);
    }
};

// Fast-minus-slow envelope: lights up on attacks. Output is smoothed so it can't ripple at audio rate.
struct TransientDetector
{
    double fast = 0, slow = 0, af = 0, rf = 0, as = 0, rs = 0, sm = 0, smC = 0;
    void prepare (double fs)
    {
        af = std::exp (-1.0 / (0.003 * fs)); rf = std::exp (-1.0 / (0.03 * fs));
        as = std::exp (-1.0 / (0.03 * fs));  rs = std::exp (-1.0 / (0.25 * fs));
        smC = 1.0 - std::exp (-2 * kPi * 40.0 / fs);
        fast = slow = sm = 0;
    }
    inline double process (double x)
    {
        const double a = std::fabs (x);
        fast = a + (a > fast ? af : rf) * (fast - a);
        slow = a + (a > slow ? as : rs) * (slow - a);
        const double t = std::min (std::max ((fast - slow) / (slow + 0.02), 0.0), 1.0);
        sm += smC * (t - sm);
        return sm;
    }
};

class SpringReverb
{
public:
    static constexpr int kDriveSteps = 33;

    void prepare (double fsIn)
    {
        fs = fsIn;
        for (int i = 0; i < kNumLines; ++i) lines[(size_t) i].prepare (fs, i);
        boingChain.init (64); boingChain.setSections (56); boingChain.setTau (14.0 * fs / 48000.0);
        earlyL.init (32); earlyR.init (32);
        { const double k = fs / 48000.0; const int len[3] = { 149, 254, 427 };
          for (int i = 0; i < 3; ++i) { eDiffL[(size_t) i].init ((int) std::round (len[i] * k), 0.65f); eDiffR[(size_t) i].init ((int) std::round (len[i] * 1.13 * k), 0.65f); } }
        earlyL.setSections (28); earlyR.setSections (28);
        det.prepare (fs);
        for (auto* b : { &inHpL, &inHpR, &inHp2L, &inHp2R, &inLpL, &inLpR, &inLp2L, &inLp2R, &shelfL, &shelfR }) b->reset();
        setModel (0);
        setParams (2.0, 0.5, 0.5, 0.5, 0.2);
    }

    void setModel (int m)
    {
        model = std::min (std::max (m, 0), kNumModels - 1);
        const auto& M = kModels[model];
        for (auto& l : lines) l.setSections (M.sections);
    }

    void setLab (const Lab& l) { lab = l; lab.springs = std::min (std::max (lab.springs, 1), kLinesPerSide); }

    void setParams (double decaySec, double tension, double bright, double boingy, double drive01)
    {
        const auto& M = kModels[model];
        for (auto* b : { &inHpL, &inHpR }) b->onePoleHP (fs, M.inLoHz * lab.inLoScale);
        for (auto* b : { &inHp2L, &inHp2R }) b->highpass (fs, M.inLoHz * lab.inLoScale);
        for (auto* b : { &inLpL, &inLpR }) b->lowpass (fs, M.inHiHz * lab.inHiScale, 0.5412);
        for (auto* b : { &inLp2L, &inLp2R }) b->lowpass (fs, M.inHiHz * lab.inHiScale, 1.3066);
        const double t60u = decaySec * M.decayScale;
        const double t60 = t60u * lab.decayComp;   // decayComp calibrated so the knob reads the mid-band T60
        const double loopScale = std::exp (-(tension - 0.5) * 1.0);        // tighter spring -> shorter round trip
        const double damp = M.dampHz * std::pow (2.0, (bright - 0.5) * 2.5) * std::pow (1.4, (tension - 0.5) * 2.0);
        const double tau = M.tau * (fs / 48000.0) * (0.75 + 0.5 * boingy);  // boingy also deepens the chirp
        // unrelated loop-length ratios so the springs never line up into a comb
        static const double mult[kNumLines] = { 1.00, 1.31, 1.73, 2.27, 1.12, 1.47, 1.93, 2.53 };
        for (int i = 0; i < kNumLines; ++i)
            lines[(size_t) i].setTarget (M.loopMs * 0.001 * fs * loopScale * mult[i], tau, t60, damp, M.hpHz, lab.mod * fs / 48000.0, lab.lowRate, lab.hiRate * M.hiScale * std::pow (2.0, (0.5 - bright) * 2.0), lab.hiCorner);
        for (auto& l : lines) { l.setSpread (lab.spread); l.setDiffusion (lab.diffusion); }
        boingAmt = boingy * M.boing * 5.5;
        const double d = std::min (std::max (drive01 + M.driveBase, 0.0), 1.0);
        drvL.set (d, lab.driveMaxDb); drvR.set (d, lab.driveMaxDb);
        for (int i = 0; i < 3; ++i) { eDiffL[(size_t) i].setGain (lab.earlyDiff); eDiffR[(size_t) i].setGain (lab.earlyDiff); }
        earlyL.setTau (lab.earlyTau * fs / 48000.0); earlyR.setTau (lab.earlyTau * 1.12 * fs / 48000.0);
        const double shelf = (bright - 0.5) * 12.0;
        shelfL.highShelf (fs, 3000.0, shelf); shelfR.highShelf (fs, 3000.0, shelf);
        outGain = M.trim;
        cosA = std::cos (lab.coupling); sinA = std::sin (lab.coupling);
    }

    inline void process (float inL, float inR, float& wetL, float& wetR)
    {
        const double bl = inHp2L.process (inHpL.process (inLp2L.process (inLpL.process (drvL.process (inL)))));
        const double br = inHp2R.process (inHpR.process (inLp2R.process (inLpR.process (drvR.process (inR)))));
        const double tr = det.process (0.5 * ((double) inL + (double) inR));
        const double boing = boingAmt * boingChain.process (tr * 0.5 * (bl + br));
        const double sigL = 0.75 * bl + 0.25 * br + boing, sigR = 0.25 * bl + 0.75 * br + boing;
        double yl[kLinesPerSide] = {}, yr[kLinesPerSide] = {}, l = 0, r = 0;
        const int n = lab.springs;
        for (int i = 0; i < n; ++i)
        {
            yl[i] = lines[(size_t) i].readOut();                     yr[i] = lines[(size_t) (i + kLinesPerSide)].readOut();
            l += lines[(size_t) i].outputNorm() * yl[i];             r += lines[(size_t) (i + kLinesPerSide)].outputNorm() * yr[i];
        }
        mix (yl); mix (yr);
        for (int i = 0; i < n; ++i) { lines[(size_t) i].writeIn (sigL, yl[i]); lines[(size_t) (i + kLinesPerSide)].writeIn (sigR, yr[i]); }
        const double lineGain = lab.loopGain / std::sqrt ((double) n);
        double eL = earlyL.process (bl) + 0.5 * boing, eR = earlyR.process (br) + 0.5 * boing;
        for (int i = 0; i < 3; ++i) { eL = eDiffL[(size_t) i].process (eL); eR = eDiffR[(size_t) i].process (eR); }
        wetL = (float) (shelfL.process ((lineGain * l + lab.early * eL) * outGain));
        wetR = (float) (shelfR.process ((lineGain * r + lab.early * eR) * outGain));
    }

    void reset()
    {
        for (auto& l : lines) l.reset();
        boingChain.reset(); earlyL.reset(); earlyR.reset(); det.prepare (fs);
        for (auto& d : eDiffL) d.reset();
        for (auto& d : eDiffR) d.reset();
        for (auto* b : { &inHpL, &inHpR, &inHp2L, &inHp2R, &inLpL, &inLpR, &inLp2L, &inLp2R, &shelfL, &shelfR }) b->reset();
    }
    int getModel() const { return model; }

private:
    // Orthogonal feedback mixing (two layers of pairwise rotations): energy-preserving, so decay is still set
    // by each spring's own gain, but echoes now multiply on every pass instead of repeating on a fixed grid.
    inline void mix (double* y) const
    {
        const double c = cosA, sn = sinA;
        double a = c * y[0] + sn * y[1], b = -sn * y[0] + c * y[1];
        double d = c * y[2] + sn * y[3], e = -sn * y[2] + c * y[3];
        y[0] = c * a + sn * d; y[2] = -sn * a + c * d;
        y[1] = c * b + sn * e; y[3] = -sn * b + c * e;
    }
    double cosA = 1.0, sinA = 0.0;
    Lab lab;

    double fs = 48000, boingAmt = 0.5, outGain = 1.0;
    int model = 0;
    std::array<SpringLine, kNumLines> lines;
    AllpassChain boingChain, earlyL, earlyR;
    std::array<Diffuser, 3> eDiffL, eDiffR;
    TransientDetector det;
    DriveStage drvL, drvR;
    Biquad inHpL, inHpR, inHp2L, inHp2R, inLpL, inLpR, inLp2L, inLp2R, shelfL, shelfR;
};
} // namespace spr
