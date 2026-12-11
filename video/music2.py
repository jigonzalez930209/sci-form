"""Procedural soundtrack for Video 2 synced to 87.5s scene transitions."""
import numpy as np, wave
SR = 44100; DUR = 87.5
t = np.arange(int(SR * DUR)) / SR
def env(x, a, r): return np.clip(x / a, 0, 1) * np.clip((DUR - x) / r, 0, 1)
chords = [[130.8, 196.0, 261.6, 329.6], [116.5, 174.6, 233.1, 293.7], [103.8, 155.6, 207.7, 261.6], [116.5, 174.6, 233.1, 311.1]]
pad = np.zeros_like(t); L = 11.0
for i, ch in enumerate(chords * 3):
    s = i * L; m = (t > s - 2.5) & (t < s + L + 2.5)
    w = np.clip(1 - np.abs((t[m] - (s + L / 2)) / (L / 2 + 2.5)), 0, 1) ** 0.7
    for k, f in enumerate(ch):
        for det in (-0.6, 0.6):
            pad[m] += w * np.sin(2 * np.pi * (f + det) * t[m] + k) * (0.5 if k else 0.8)
pad /= np.abs(pad).max()
beat = 60 / 112; ph = t % beat
kick = np.sin(2 * np.pi * (52 + 85 * np.exp(-ph * 32)) * ph) * np.exp(-ph * 9.5) * (t > 4.5) * (t < 82.0)
starts = [4.5, 9.0, 16.5, 25.5, 33.5, 41.5, 49.5, 56.5, 64.5, 74.0, 82.0]
ping = np.zeros_like(t)
for s in starts:
    m = t >= s; x = t[m] - s
    ping[m] += np.sin(2 * np.pi * 1480.0 * x) * np.exp(-x * 5.5) * 0.45 + np.sin(2 * np.pi * 2217.5 * x) * np.exp(-x * 7.5) * 0.22
mix = 0.40 * pad + 0.24 * kick + 0.18 * ping
mix *= env(t, 0.8, 2.5)
mix = np.tanh(mix * 1.2) * 0.8
st = np.stack([mix, np.roll(mix, 280)], 1)
with wave.open('music2.wav', 'wb') as w:
    w.setnchannels(2); w.setsampwidth(2); w.setframerate(SR); w.writeframes((st * 32767).astype(np.int16).tobytes())
print("WROTE music2.wav")
