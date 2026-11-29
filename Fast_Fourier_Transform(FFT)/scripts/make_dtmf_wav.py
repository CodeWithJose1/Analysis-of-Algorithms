"""Synthetic DTMF data set: realistic key sequences in noise, written as WAV files.

Realism: random key and pause durations (tones 70-250 ms, pauses 60-250 ms),
frequency error up to +-1.5 % (the tolerance of the standard), white noise at a
given SNR (signal power measured over the tone segments only), and two sample
rates (8 kHz telephony, 44.1 kHz consumer audio).

Two channels:
  electrical  level difference ("twist") of up to +-3 dB, as on a phone line;
  acoustic    the low (row) group is attenuated by 0-18 dB, as measured when a
              phone speaker is recorded with a laptop microphone (small speakers
              reproduce 700-950 Hz worse than 1200-1650 Hz). This channel was
              added after a first look at the real recordings revealed the mismatch.

Usage: python3 scripts/make_dtmf_wav.py [out_dir]   (default data/dtmf_synth)
Writes <out_dir>/*.wav and <out_dir>/labels.csv.
"""
import os
import sys
import wave

import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join("data", "dtmf_synth")
os.makedirs(OUT, exist_ok=True)
ROWS, COLS = [697, 770, 852, 941], [1209, 1336, 1477, 1633]
KEYS = ["123A", "456B", "789C", "*0#D"]
rng = np.random.default_rng(2030)


def make(seq, fs, snr_db, channel):
    parts, mask = [np.zeros(int(0.3 * fs))], [np.zeros(int(0.3 * fs), bool)]
    for ch in seq:
        r = next(i for i, row in enumerate(KEYS) if ch in row)
        c = KEYS[r].index(ch)
        dur = rng.uniform(0.07, 0.25)
        t = np.arange(int(dur * fs)) / fs
        f1 = ROWS[r] * (1 + rng.uniform(-0.015, 0.015))
        f2 = COLS[c] * (1 + rng.uniform(-0.015, 0.015))
        if channel == "electrical":
            low_gain = 10 ** (rng.uniform(-3, 3) / 20)
        else:  # acoustic: low group attenuated by the speaker/microphone response
            low_gain = 10 ** (-rng.uniform(0, 18) / 20)
        tone = low_gain * np.sin(2 * np.pi * f1 * t + rng.uniform(0, 2 * np.pi)) + \
            np.sin(2 * np.pi * f2 * t + rng.uniform(0, 2 * np.pi))
        ramp = np.minimum(1, np.minimum(t, t[::-1]) / 0.005)  # 5 ms fade in/out, like a real keypad
        parts += [tone * ramp, np.zeros(int(rng.uniform(0.06, 0.25) * fs))]
        mask += [np.ones(len(t), bool), np.zeros(len(parts[-1]), bool)]
    x, m = np.concatenate(parts), np.concatenate(mask)
    p_signal = np.mean(x[m] ** 2)
    x = x + rng.standard_normal(len(x)) * np.sqrt(p_signal / 10 ** (snr_db / 10))
    return 0.25 * x / np.max(np.abs(x))


labels = ["file,sequence,sample_rate,snr_db,channel"]
for channel in ["electrical", "acoustic"]:
  for fs in [8000, 44100]:
    for snr in [30, 20, 10, 5, 0, -5]:
        for rep in range(3):
            seq = "".join(rng.choice(list("0123456789*#ABCD"), size=12))
            name = f"synth_{channel[:4]}_{fs}_snr{snr:+d}_{rep}.wav"
            x = make(seq, fs, snr, channel)
            with wave.open(os.path.join(OUT, name), "wb") as f:
                f.setnchannels(1)
                f.setsampwidth(2)
                f.setframerate(fs)
                f.writeframes((x * 32767).astype("<i2").tobytes())
            labels.append(f"{name},{seq},{fs},{snr},{channel}")
with open(os.path.join(OUT, "labels.csv"), "w") as f:
    f.write("\n".join(labels) + "\n")
print(f"wrote {len(labels) - 1} files to {OUT}")
