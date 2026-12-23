"""Spectral dimension of R^4 x T^n (circles of radius R): d_s = 4 + n h(t),
t = sigma/R^2, h(t) = 2 t <k^2>_t with weights exp(-t k^2), k in Z."""
import mpmath as mp
mp.mp.dps = 30
def h(t):
    t = mp.mpf(t)
    K = int(mp.ceil(mp.sqrt(80/t))) + 5
    num = mp.fsum(k*k*mp.e**(-t*k*k) for k in range(-K, K+1))
    den = mp.fsum(mp.e**(-t*k*k) for k in range(-K, K+1))
    return 2*t*num/den
def h_dual(t):
    # Poisson-dual form, accurate for small t: theta = sqrt(pi/t) sum exp(-pi^2 m^2/t)
    t = mp.mpf(t)
    th = lambda tt: mp.sqrt(mp.pi/tt)*mp.fsum(mp.e**(-mp.pi**2*m*m/tt) for m in range(-30, 31))
    return -2*t*mp.diff(lambda tt: mp.log(th(tt)), t)
if __name__ == "__main__":
    for t in ["0.01","0.1","0.5","1","2","3","5","10","20"]:
        print(t, mp.nstr(h(t), 12), mp.nstr(h_dual(t), 12), " d_s(n=6) =", mp.nstr(4+6*h(t), 8))
    # monotonicity check on a grid
    import math
    prev = 2.0; ok = True
    for i in range(1, 4001):
        t = 10**(-3 + 5*i/4000)
        v = float(h(t))
        if v > prev + 1e-15: ok = False; print("non-monotone at", t)
        prev = v
    print("monotone decreasing on [1e-3,1e2]:", ok)
    # crossover: t with h(t)=1/2
    print("h(t)=1/2 at t =", mp.nstr(mp.findroot(lambda t: h(t)-mp.mpf(1)/2, 1.5), 12))
