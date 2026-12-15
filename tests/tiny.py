"""A small bank that touches every part of the format: a modal template, a looped
one, both patches, a short room, two pieces (one looping, one with fades).
Deterministic; needs only numpy."""
import os, sys, struct
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "src"))
import numpy as np, tine, room

class Planes:
    def __init__(s): s.p = {k: [] for k in tine.PLANES}
    def put(s, name, *v): s.p[name].extend(int(x) for x in v)
    def f64(s, *v): s.p["f64"].extend(int(np.float64(x).view(np.int64)) for x in v)
    def f32(s, name, x): s.p[name].append(int(np.float32(x).view(np.int32)))
    def bytes(s):
        out = bytearray(tine.MAGIC) + bytes([len(tine.PLANES)])
        for k in tine.PLANES:
            a = np.array(s.p[k], np.int64); lo, hi = (a.min(), a.max()) if len(a) else (0, 0)
            w = 1 if -128 <= lo and hi < 128 else 2 if -32768 <= lo and hi < 32768 else 4 if -2**31 <= lo and hi < 2**31 else 8
            out += struct.pack("<BI", w, len(a)) + a.astype({1: "<i1", 2: "<i2", 4: "<i4", 8: "<i8"}[w]).tobytes()
        return bytes(out)

def room_record(gain=1.0):
    f = lambda v: float(np.float32(v))
    lp = [[f(0.08), f(0.16), f(0.08), 1.0, f(-1.03), f(0.35)]]
    bp = lambda: [[f(0.02), 0.0, f(-0.02), 1.0, f(-1.9), f(0.96)]]
    return room.record_bytes(dict(length=12000, state=0x1234567890abcdef1234567890abcdef, inc=0xda3e39cb94b95bdbda3e39cb94b95bdb,
        predelay=0.01, fade=0.02, gain=gain, taps=[(5.0, 0.1, 1), (9.0, 0.05, -1)], early_sos=lp,
        bands=[(100.0, 1000.0, 0.3, 0.2, bp()), (1000.0, 6000.0, 0.2, 0.1, bp())]))

def bank(seed=1, gain=1.0):
    g = np.random.default_rng(seed); pl = Planes()
    bands = [0, 200, 800, 2000, 5000, 12000, 24000]
    pl.put("hdr", 1, 2, 2, 2, len(bands)); pl.put("hdr", 48000, 24000); pl.put("hdr", *bands)   # version 1, the pieces' lengths
    # modal: rate 48000, 9600 samples, attack 240 + crossfade 144
    pl.put("hdr", 0, 48000, 9600); pl.f64(220.0, 1e-4, 1 / 256, 0.5); pl.put("hdr", 6, 240, 144, 5)
    pl.put("att", *g.integers(-40, 40, 384))
    for k in range(5):
        J = 1 + k % 2; pl.put("k", 1 if k else 1); pl.put("J", J)
        for _ in range(J):
            pl.put("decay", g.integers(-100, 300)); pl.put("dfreq", g.integers(-200, 200))
            pl.put("mdb", g.integers(-80, -20)); pl.put("mph", g.integers(0, 64))
    # looped: rate 44100, 30000 samples, loop 8000..20000, crossfade 1323
    pl.put("hdr", 1, 44100, 30000, 8000, 20000, 1323); pl.f64(0.5); pl.put("hdr", 6)
    for N, nl, env in ((8000 + 1323, 50, True), (12000, 30, False)):
        bins = np.sort(g.choice(np.arange(1, N // 2), nl, replace=False))
        pl.put("hdr", nl); pl.put("bin", *np.diff(bins, prepend=0)); pl.put("ldb", *g.integers(-90, -30, nl)); pl.put("lph", *g.integers(0, 64, nl))
        pl.put("nb", *np.diff(g.integers(-140, -100, len(bands) - 1), prepend=0))
        if env:
            hop = 882; nf = N // hop + 1; pl.put("hdr", hop, nf); pl.put("ne", *np.diff(g.integers(-12, 6, nf), prepend=0))
    # patches: a bell-like one and a pad-like one
    for p in (dict(gain=.116, tilt=.34, extra=.4, tau=.007, decay=.98, release=3.2, pm_depth=0, pm_rate=0, vref=68, vexp=1.42, part=.9, apow=1, fade=240, taps=[1, .14],
                   partials=[(1, .68, 0, 0, 0), (1.0021, .32, 0, 0, 0), (2.008, .22, 0, 5, 0)]),
              dict(gain=.067, tilt=0, extra=.6, tau=.38, decay=0, release=2.05, pm_depth=.19, pm_rate=.29, vref=68, vexp=1.42, part=.6, apow=2, fade=240, taps=[1],
                   partials=[(1, .54, 0, 0, 1), (1.003, .28, .6, 0, 0), (2, .24, 0, 0, -1)])):
        pl.f64(*(p[k] for k in ("gain", "tilt", "extra", "tau", "decay", "release", "pm_depth", "pm_rate", "vref", "vexp", "part")))
        pl.put("hdr", p["apow"], p["fade"], len(p["taps"])); pl.f64(*p["taps"]); pl.put("hdr", len(p["partials"]))
        for a, b, c, d, e in p["partials"]: pl.f64(a, b, c, d); pl.put("hdr", e)
    rec = room_record(gain); pl.put("hdr", len(rec)); pl.put("room", *[b - 256 if b > 127 else b for b in rec])
    # piece 0: loops, 1 s, tail 0.5 s
    pl.put("hdr", 48000, 72000, 1, 123, 0, 0, 5); pl.f64(1.3, 0.8, 29.0)
    def lin(frame, key, n, rate, p0):
        pl.put("ev", frame, 0); pl.put("key", key); pl.put("hdr", n, 0); pl.f32("rate", rate); pl.put("pos0", p0); pl.put("tone", 0)
        pl.put("g.n", 3); pl.put("g.dt", 0, 20, n // 240 + 1 - 20); pl.put("g.db", -60, 50, -120)
    lin(-500, 0, 9000, 1.0, 0)
    pl.put("ev", 3000, 0); pl.put("key", 1); pl.put("hdr", 40000, 4); pl.f32("rate", 0.93); pl.put("pos0", 300)
    pl.put("pc.dt", 0, 40, 80, 300); pl.put("pc.c", 0, 30, -60, 20); pl.put("tone", 1, 200, 40)
    pl.put("g.n", 2); pl.put("g.dt", 0, 168); pl.put("g.db", -80, 30)
    pl.put("ev", 1000, 1); pl.put("syn", 0, 72, 90, 0, 16 * 9000, 9000 + 19200)
    pl.put("ev", 3600, 1); pl.put("syn", 0, 72, 90, 1, 16 * 9000, 9000 + 19200)
    pl.put("ev", 2000, 1); pl.put("syn", 1, 60, 50, 0, 16 * 20000, 20000 + 28800)
    # piece 1: once, fades
    pl.put("hdr", 24000, 24000, 0, 0, 480, 4000, 2); pl.f64(0.5, 1.1, 40.0)
    lin(100, 1, 20000, 1.5, 128)
    pl.put("ev", 50, 1); pl.put("syn", 1, 48, 127, 0, 0, 5000)
    return pl.bytes()

if __name__ == "__main__":
    open(sys.argv[1], "wb").write(bank())
