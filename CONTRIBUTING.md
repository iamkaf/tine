# Contributing

Bug reports, fixes and measurements are welcome. Open an [issue](https://github.com/iamkaf/tine/issues) for a bug or an idea, and a pull request for a change. Report a suspected vulnerability privately, as the [security policy](SECURITY.md) describes, not in a public issue.

## Keep the bytes

The C decoder, `src/tine.c`, is held to the Python reference, `src/tine.py` (with `room.py`, `conv.py` and `dmath.py`), sample for sample. A change to how anything is computed goes into both, in the same order of operations: both use IEEE doubles, their own `exp`, `log`, `sqrt` and `sincos`, and no fused multiply-add. A change to the format goes into [FORMAT.md](FORMAT.md) too, and needs a new version in the header.

## Run the tests

```sh
python3 -m pip install numpy
python3 tests/test.py [mutants] [bank ...]
```

It builds the decoder twice, plain and with address and undefined-behaviour sanitizers (clang, or `SAN_CC`), checks the C decoder against the Python one on a small bank that covers the format and on any bank given, checks that steps taken back (`tests/keep.c`) leave no trace, then decodes mutated banks: both decoders must reject each alike or decode it alike, and the sanitized build must survive every one. If you add a check to a decoder, add it to both.

CI runs it on Linux with GCC and Clang and on an arm64 Mac. A pull request needs it to pass.

## Write the change

Keep the decoder freestanding: no C library but `memcpy`, `memmove`, `memset` and `memcmp`, all memory from the caller's arena, no stack frame over 2 KB. If a change affects its size or the numbers in the README, measure them again and update the tables.

Make each commit one change. Write its subject as a short plain sentence, and use its body to say why the change is needed and anything a reader of the diff can't see.
