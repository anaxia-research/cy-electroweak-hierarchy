import math, os, sys, random
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import benchmark, window, spectral, tadpole

def test_benchmark():
    b = benchmark.benchmark(0.4)
    assert abs(b["Rsing_m"] - 8.059e-27) / 8.059e-27 < 1e-3
    assert abs(b["Ms_over_rootgs"] - 9.972e5) / 9.972e5 < 1e-3
    assert abs(b["mKK_GeV"] - 40.20) < 0.05
    assert abs(b["VolSigma"] - 15.09) < 0.01
    # master equation reproduces M_EW = 100 GeV
    mew = 1/(math.sqrt(0.4)*b["Ms"]*b["R_GeVinv"]**1.5*math.sqrt(b["Rsing_GeVinv"]))
    assert abs(mew - 100) < 1e-6

def test_window_random():
    random.seed(1)
    for _ in range(2000):
        n = random.choice([1, 2, 3, 6, 9])
        A, C = random.uniform(.1, 3), random.uniform(.1, 3)
        beta = random.uniform(2.5, 5)
        B = math.sqrt(beta*A*C)
        lo, hi = window(n) if False else window.window(n)
        m = window.minimum(n, A, B, C)
        assert (m is not None) == (beta > lo)
        if m is not None and abs(beta-4) > 1e-9:
            assert (m[1] > 0) == (beta < 4)

def test_casimir_limit():
    assert abs(window.casimir_threshold(4.000001, 1.0, 1.0) - 1.0) < 1e-3

def test_spectral_duality():
    for t in (0.3, 1.0, 2.0, 5.0):
        assert abs(float(spectral.h(t) + spectral.h(math.pi**2/t)) - 1) < 1e-20
    assert abs(float(spectral.h(math.pi)) - 0.5) < 1e-20

def test_tadpole():
    vals = [tadpole.C_mid(N) for N in (100, 200)]
    rich = (4*vals[1] - vals[0]) / 3
    assert abs(rich - 0.2276720258) < 1e-8
