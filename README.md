# Single rings for weak polarization in pulsar timing

Partial solution for [PC-91012](https://github.com/OpenRSI-Foundation/physics-commons/issues/9038), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

[Paper](proof.pdf) and [source](proof.md) prove a limsup bound of 9563/6000. Section 1 specifies the arrays. Sections 3–5 derive the correction and limiting functions, and Sections 6–7 explain the interval estimates. The existence and value of the limit remain open.

## Certificate

We used Python 3.12.3 and python-flint 0.9.0. Run from this directory.

```sh
python3 -B verify.py
```

The first 18 output lines give the case, number of accepted boxes and maximum splitting depth. The next two lines report tail comparisons and rejection of an insufficient retained bound in two cases. See [check_output.txt](check_output.txt). This certificate concerns the limiting inequalities. It does not give a threshold size for a finite array.

## Additional tests

The optional diagnostics also use NumPy 2.6.0. Run with Python assertions enabled.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B audit.py
```

Compare the remaining output, allowing for floating-point differences. This checks individual Cartesian antennas against the ring formula in 56 settings, the height and trace limits using finite ring sums, and the compact formula using 24 direct prefix sums. At the largest sizes only ring means are evaluated. No finite grid of directions is used as a proof.

See [research record](log.md) and [selected timestamped excerpts](actions.jsonl) for the development and limitations. Drafts in the record are superseded by the paper.

Run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler to recreate proof.pdf and a build/ directory.
