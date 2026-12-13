# Q1 standalone clock

This is the exact clock.py from A0-host-Q1-r3.1.zip, SHA-256
818ecae408d7e20687b40b24f09d56befcb68218704fc15acb8f69812d3fc20d.
The 14 manufactured cases retain the original clock assertions and patch the
clock directly. The receipt reader, full-pair test and private inputs are excluded.

Run `python -B -m unittest -v research.a0_host.test_clock` from the repository
root. Verify the manifest with `sha256sum -c SHA256SUMS` from this directory.

The projection expects 100 finite binary64 values. The scan uses a native tick
of 1/40 and two guard rows. Period comparisons refer only to the observed set.
Without an independent anchor the expected crossing structure remains indeterminate.
Reconstruction width is distinct from timing accuracy. The timing line abstains
and quarter_times remains empty. No output authorizes downstream sampling.
