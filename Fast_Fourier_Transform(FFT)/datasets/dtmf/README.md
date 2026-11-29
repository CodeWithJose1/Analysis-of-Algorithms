# DTMF recordings (test set)

Four recordings of a smartphone dial pad (keypad tones), captured with the
built-in microphone of a laptop (Nobara Linux, `pw-record --rate 8000
--channels 1 --format s16`). Mono, 16-bit, 8 kHz, 14-18 s each.

| File | Condition |
|---|---|
| `quiet_1.wav` | quiet room, phone close to the microphone |
| `quiet_2.wav` | quiet room, phone close to the microphone |
| `noise_1.wav` | music playing in the background |
| `far_1.wav` | phone about 2 m from the microphone |

**Role.** These files are the *test set*: no decoder parameter was tuned on
them. A first evaluation revealed that acoustic coupling attenuates the low
(row) group by ~9-18 dB; this effect was then added to the *synthetic*
development set and the decoder was re-tuned on that set only.

**Ground truth (`labels.csv`).** From the recording log. For `noise_1` and
`far_1` the log was confirmed by the offline annotation
(`scripts/annotate_dtmf.py`). For `quiet_1` and `quiet_2` the log was
inaccurate (it was written from memory after recording), so their labels were
taken from the offline annotation, which measures each press over its full
duration with ~1 Hz resolution and reports both frequencies for manual
checking. In `noise_1` two background-music events (an octave pair, e.g.
783 + 1566 Hz) resemble DTMF pairs but deviate more than the 1.5 % tolerance;
they are not keys ("talk-off" test).
