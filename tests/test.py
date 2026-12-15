"""The decoder's tests: the C decoder against the Python reference, byte for
byte, on a small bank that covers the format; then mutated banks, which both
must reject alike or decode alike, and which the C decoder, built with address
and undefined-behaviour sanitizers, must survive. Args: [mutants] [bank ...]
(extra banks are checked for equality too)."""
import os, sys, subprocess, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "src")); sys.path.insert(0, HERE)
import numpy as np, tine, tiny

CC = os.environ.get("CC", "cc")
SAN_CC = os.environ.get("SAN_CC", "clang")      # needs the sanitizer runtimes
FLAGS = ["-std=c11", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-DTINE_MAIN"]

def build(tmp):
    plain = os.path.join(tmp, "tine"); san = os.path.join(tmp, "tine-san")
    subprocess.run([CC, *FLAGS, "-o", plain, os.path.join(ROOT, "src", "tine.c")], check=True)
    subprocess.run([SAN_CC, *FLAGS, "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-o", san, os.path.join(ROOT, "src", "tine.c")], check=True)
    return plain, san

def c_decode(exe, path, piece, out, timeout=60, step=None):
    env = dict(os.environ, ASAN_OPTIONS="allocator_may_return_null=1", TINE_WORK_MB="256")
    if step: env["TINE_STEP"] = str(step)
    r = subprocess.run([exe, path, str(piece), out], capture_output=True, timeout=timeout, env=env)
    if r.returncode == 0: return np.fromfile(out, "<i2")
    err = r.stderr.decode(errors="replace")
    if r.returncode == 1 and "tine: error" in err: return int(err.split("error")[1].split()[0])
    raise AssertionError(f"C decoder crashed ({r.returncode}): {err[-2000:]}")

def py_decode(data):
    try: return tine.decode(data)
    except tine.BadBank: return None

def equal_bank(exe, data, tmp, label):
    path = os.path.join(tmp, "bank.tine"); open(path, "wb").write(data)
    ref = tine.decode(data)
    for i, y in enumerate(ref):
        c = c_decode(exe, path, i, os.path.join(tmp, "out.raw"), timeout=1200)
        assert not isinstance(c, int), f"{label} piece {i}: C rejected ({c})"
        assert np.array_equal(c, y), f"{label} piece {i}: {np.sum(c != y)} samples differ"
        for step in (1, 250000):                  # a step at a time: the same samples
            c = c_decode(exe, path, i, os.path.join(tmp, "out.raw"), timeout=1200, step=step)
            assert not isinstance(c, int) and np.array_equal(c, y), f"{label} piece {i}: stepped by {step}, differs"
        order = ",".join(str(k) for k in [*range(i + 1, len(ref)), *range(i + 1)])   # after the others, their templates kept
        c = c_decode(exe, path, order, os.path.join(tmp, "out.raw"), timeout=1200, step=7777)
        assert not isinstance(c, int) and np.array_equal(c, y), f"{label} piece {i}: after {order[:-2]}, kept, differs"
    print(f"ok  {label}: {len(ref)} pieces, C equals Python, whole, a step at a time, and after the others kept", flush=True)

def keep_test(tmp):
    """Steps taken back (tine_keep_first) leave no trace, over two banks of different rooms."""
    exe = os.path.join(tmp, "keep"); paths = [os.path.join(tmp, f"room{i}.tine") for i in range(2)]
    for p, gain in zip(paths, (1.0, 0.5)): open(p, "wb").write(tiny.bank(gain=gain))
    subprocess.run([CC, *FLAGS[:-1], "-o", exe, os.path.join(HERE, "keep.c")], check=True)
    print(subprocess.run([exe, *paths], check=True, capture_output=True, text=True, timeout=600).stdout, end="", flush=True)

def mutate(data, g):
    b = bytearray(data); kind = g.integers(5)
    if kind == 0:                      # one byte anywhere
        b[g.integers(len(b))] = g.integers(256)
    elif kind == 1:                    # a few bytes flipped
        for _ in range(g.integers(1, 4)): b[g.integers(len(b))] ^= 1 << g.integers(8)
    elif kind == 2:                    # truncated
        b = b[:g.integers(len(b))]
    elif kind == 3:                    # an extreme value somewhere past the plane table
        i = g.integers(5, len(b) - 1); b[i] = [0, 0x7f, 0x80, 0xff][g.integers(4)]
    else:                              # a run of bytes rewritten
        i = g.integers(len(b)); n = g.integers(1, 9)
        for j in range(i, min(len(b), i + n)): b[j] = g.integers(256)
    return bytes(b)

def main():
    np.seterr(all="ignore")
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    with tempfile.TemporaryDirectory() as tmp:
        plain, san = build(tmp)
        base = tiny.bank()
        equal_bank(plain, base, tmp, "tiny bank")
        keep_test(tmp)
        for p in sys.argv[2:]: equal_bank(plain, open(p, "rb").read(), tmp, os.path.basename(p))
        g = np.random.default_rng(7); seen = {"reject": 0, "decode": 0, "memory": 0}; t0 = time.time()
        last = None
        for k in range(n):
            m = mutate(base, g); path = os.path.join(tmp, "m.tine"); open(path, "wb").write(m)
            outs = []
            for piece in (0, "0,1" if k % 2 else 1):   # every other piece 1 after 0, the templates kept
                outs.append(c_decode(san, path, piece, os.path.join(tmp, "m.raw"), step=[None, 1, 5000][k % 3]))
            if any(isinstance(o, int) and o == -2 for o in outs): seen["memory"] += 1; continue
            ref = py_decode(m)
            if ref is None:
                assert isinstance(outs[1], int), f"mutant {k}: Python rejects, C decodes piece 1"
                seen["reject"] += 1
            else:
                for i, o in enumerate(outs):
                    assert not isinstance(o, int), f"mutant {k}: C rejects piece {i} ({o}), Python decodes"
                    assert np.array_equal(o, ref[i]), f"mutant {k}: piece {i} differs"
                seen["decode"] += 1
        print(f"ok  {n} mutants in {time.time() - t0:.0f} s: {seen}", flush=True)

if __name__ == "__main__":
    main()
