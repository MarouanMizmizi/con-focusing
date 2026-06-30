# Verified crossover certificate

This folder holds a single **proof artifact**, separate from the MATLAB
reproducibility suite in `../code/`.

`certify_crossover.py` is the verified, computer-assisted certificate that backs
the proof of Theorem 2(d) and Corollary 1 (uniqueness of the focusing/steering
crossover): the middle regime of the argument is discharged in **Arb ball
(interval) arithmetic**, so every printed sign, bound, and bracket is a rigorous
enclosure that accounts for rounding. It confirms the unique crossing at
`N_F* ∈ [1.94698, 1.94742]` for `ρ = 1`, and the confinement of the zeros for
`ρ ∈ [0.1, 1]`.

This is a one-off certificate, not part of the figure-reproduction code; it is
the only Python file in the release because verified interval arithmetic is not
available in base MATLAB. The supplementary material refers to it by name.

## Running

```bash
pip install python-flint
python3 certify_crossover.py
```

Expected output includes:

```
[T2d] rho = 1
  unique simple zero in [1.94698, 1.94742]: True
```
