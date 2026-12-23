"""Lattice tadpole constant C for a free scalar on a spatial cubic lattice
with continuous time:  int_BZ d^3k/(2pi)^3 1/(2 w_k) = C / a^2,
w_k = (2/a) sqrt(sum sin^2(k_i a/2)).
C = (1/(2pi)^3) int_{[-pi,pi]^3} d^3q / (4 sqrt(sum sin^2(q_i/2))).
Computed with a midpoint rule on N^3 cells (origin never sampled) and
Richardson extrapolation in 1/N^2 (the 1/|q| singularity gives an O(1/N^2)
leading error for the midpoint rule)."""
import numpy as np, sys

def C_mid(N):
    h = 2*np.pi/N
    q = -np.pi + h*(np.arange(N)+0.5)
    s = np.sin(q/2)**2
    tot = 0.0
    for i in range(N):
        S = s[i] + s[:, None] + s[None, :]
        tot += np.sum(1.0/(4*np.sqrt(S)))
    return tot * h**3 / (2*np.pi)**3

if __name__ == "__main__":
    Ns = [int(x) for x in sys.argv[1:]] or [100, 200, 400]
    vals = [C_mid(N) for N in Ns]
    for N, v in zip(Ns, vals): print(N, repr(v))
    for i in range(1, len(Ns)):
        r = (Ns[i]/Ns[i-1])**2
        print("Richardson", Ns[i], (r*vals[i]-vals[i-1])/(r-1))
    print("continuum sphere cutoff pi/a: 1/8 =", 0.125)
