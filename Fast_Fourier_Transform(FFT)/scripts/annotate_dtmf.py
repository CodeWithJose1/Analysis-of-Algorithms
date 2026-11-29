"""Offline annotation of DTMF recordings, used to VERIFY (and, where the
recording log was wrong, correct) the ground-truth labels of datasets/dtmf.

It is deliberately different from the decoder under test (src/dtmf.cpp):
  - it sees the whole file at once (offline, not streaming);
  - each key press is measured over its FULL duration (~0.7 s) with a
    zero-padded FFT, so the frequency resolution is ~1 Hz instead of ~31 Hz;
  - it reports the two measured frequencies of every press, so a human can
    check each label against the DTMF table.

Usage: python3 scripts/annotate_dtmf.py [dataset_dir]   (default datasets/dtmf)
"""
import csv
import os
import sys
import wave

import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join("datasets", "dtmf")
ROWS, COLS = [697, 770, 852, 941], [1209, 1336, 1477, 1633]
KEYS = ["123A", "456B", "789C", "*0#D"]
labels = {}
if os.path.exists(os.path.join(D, "labels.csv")):
    labels = {r["file"]: r["sequence"] for r in csv.DictReader(open(os.path.join(D, "labels.csv")))}

for name in sorted(f for f in os.listdir(D) if f.endswith(".wav")):
    with wave.open(os.path.join(D, name)) as w:
        fs = w.getframerate()
        x = np.frombuffer(w.readframes(w.getnframes()), dtype="<i2").astype(float) / 32768
        x = x.reshape(-1, w.getnchannels()).mean(axis=1)
    # 1) Segmentation: windows where a low-band AND a high-band peak stand 15 dB over the median.
    n = 1 << int(np.ceil(np.log2(fs / 36)))
    hop = n // 4
    win = np.hanning(n)
    fb = np.fft.rfftfreq(n, 1 / fs)
    on = []
    for s in range(0, len(x) - n, hop):
        X = np.abs(np.fft.rfft(win * x[s:s + n])) ** 2
        med = np.median(X) + 1e-20
        on.append(X[(fb > 650) & (fb < 1000)].max() > 30 * med and X[(fb > 1150) & (fb < 1700)].max() > 30 * med)
    segs, i = [], 0
    while i < len(on):
        if on[i]:
            j = i
            while j < len(on) and on[j]:
                j += 1
            if (j - i) * hop / fs >= 0.1:
                segs.append((i * hop, (j - 1) * hop + n))
            i = j
        else:
            i += 1
    # 2) High-resolution measurement of each press over its whole duration.
    keys, rows = "", []
    for a, b in segs:
        seg = x[a:b]
        N = 1 << (int(np.ceil(np.log2(len(seg)))) + 2)
        X = np.abs(np.fft.rfft(np.hanning(len(seg)) * seg, N))
        fq = np.fft.rfftfreq(N, 1 / fs)
        lo, hi = (fq > 650) & (fq < 1000), (fq > 1150) & (fq < 1700)
        flo, fhi = fq[lo][np.argmax(X[lo])], fq[hi][np.argmax(X[hi])]
        r = int(np.argmin([abs(v - flo) for v in ROWS]))
        c = int(np.argmin([abs(v - fhi) for v in COLS]))
        dev = max(abs(flo - ROWS[r]) / ROWS[r], abs(fhi - COLS[c]) / COLS[c])
        valid = dev <= 0.015  # the tolerance of the standard
        if valid:
            keys += KEYS[r][c]
        rows.append(f"    t={a / fs:5.2f}s  {flo:6.1f} + {fhi:6.1f} Hz  -> "
                    + (f"'{KEYS[r][c]}' (deviation {100 * dev:.2f}%)" if valid
                       else f"not a key: deviation {100 * dev:.1f}% > 1.5%" +
                       (" (octave pair: musical note + harmonic)" if abs(fhi / flo - 2) < 0.01 else "")))
    print(f"{name}: annotated {keys}" + (f"   label {labels[name]}  {'OK' if labels.get(name) == keys else 'MISMATCH'}"
                                         if name in labels else ""))
    print("\n".join(rows))
