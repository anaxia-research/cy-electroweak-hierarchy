# Calabi–Yau Singularities as the Origin of the Electroweak Hierarchy

Code that reproduces every number in the paper of the same title
(Bhattacharjee, Samal, Sadhu, Singha Roy), second version of
Preprints 202603.0916.

| Script | What it checks |
|---|---|
| `src/benchmark.py` | Singular radius 8.06e-27 m, string scale over root coupling 9.97e5 GeV, benchmark (g_s = 0.4): M_s = 6.31e5 GeV, R = 4.91e-18 m, first KK mass 40.2 GeV, cycle area 15.1 string units |
| `src/tadpole.py` | Lattice tadpole constant C = 0.2276720258 (midpoint rule + Richardson extrapolation) |
| `src/window.py` | de Sitter window 4n(n+2)/(n+1)^2 < B^2/AC < 4 (192/49 for n = 6) and the Casimir threshold D_c(p) |
| `src/spectral.py` | Spectral dimension of R^4 x T^n: duality h(t) + h(pi^2/t) = 1, h(pi) = 1/2, monotone grid check |

```
pip install numpy mpmath pytest
python src/benchmark.py
python src/tadpole.py 200 400 800
python src/window.py
python src/spectral.py
pytest -q
```

Licence: see LICENSE.
