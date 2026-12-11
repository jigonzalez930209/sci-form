"""Procedural ambient soundtrack: evolving pad + soft pulse + chapter 'pings', synced to scene starts."""
import numpy as np, wave
SR = 44100; DUR = 115.5
t = np.arange(int(SR * DUR)) / SR
def env(x, a, r): return np.clip(x / a, 0, 1) * np.clip((DUR - x) / r, 0, 1)
# chord progression (Hz roots), changes every ~14.4 s
chords = [[110, 164.8, 220, 277.2], [98, 146.8, 196, 246.9], [87.3, 130.8, 174.6, 220], [98, 146.8, 196, 293.7]]
pad = np.zeros_like(t); L = 14.4
for i, ch in enumerate(chords * 3):
    s = i * L; m = (t > s - 3) & (t < s + L + 3)
    w = np.clip(1 - np.abs((t[m] - (s + L / 2)) / (L / 2 + 3)), 0, 1) ** 0.7
    for k, f in enumerate(ch):
        for det in (-0.7, 0.7):
            pad[m] += w * np.sin(2 * np.pi * (f + det) * t[m] + k) * (0.5 if k else 0.8)
pad /= np.abs(pad).max()
# gentle low-pass-ish shimmer
shim = 0.15 * np.sin(2 * np.pi * 880 * t) * (0.5 + 0.5 * np.sin(2 * np.pi * 0.05 * t)) * np.exp(-((t % 3.6) / 0.6))
# soft kick pulse after the hook
beat = 60 / 96; ph = t % beat; kick = np.sin(2 * np.pi * (50 + 80 * np.exp(-ph * 30)) * ph) * np.exp(-ph * 9) * (t > 12.5) * (t < 107.5)
# chapter pings
starts = [6.5, 12.5, 21.5, 29.5, 42.5, 50.5, 64.5, 73.5, 81, 88.5, 97.5, 107.5]
ping = np.zeros_like(t)
for s in starts:
    m = t >= s; x = t[m] - s
    ping[m] += np.sin(2 * np.pi * 1318.5 * x) * np.exp(-x * 5) * 0.5 + np.sin(2 * np.pi * 1975.5 * x) * np.exp(-x * 7) * 0.25
# typing clicks in hook
rng = np.random.default_rng(1); clicks = np.zeros_like(t)
for k in range(21):
    s = 0.8 + k * 2.4 / 21; i0 = int(s * SR); n = 900
    clicks[i0:i0 + n] += rng.standard_normal(n) * np.exp(-np.arange(n) / 120) * 0.25
mix = 0.42 * pad + 0.05 * shim + 0.22 * kick + 0.18 * ping + clicks
mix *= env(t, 1.0, 3.0)
mix = np.tanh(mix * 1.2) * 0.8
st = np.stack([mix, np.roll(mix, 300)], 1)
with wave.open('music.wav', 'wb') as w:
    w.setnchannels(2); w.setsampwidth(2); w.setframerate(SR); w.writeframes((st * 32767).astype(np.int16).tobytes())
