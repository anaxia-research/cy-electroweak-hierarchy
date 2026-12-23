"""Benchmark numbers for the corrected geometric hierarchy relations."""
import math
HBARC = 1.973269804e-16  # GeV m
MPL = 2.435e18           # reduced Planck mass, GeV
V = 246.22               # Higgs vev, GeV
MEW = 100.0              # reference electroweak scale, GeV
MH = 125.25

def gev_inv_to_m(x): return x * HBARC

def benchmark(gs=0.4):
    Rs = (V * MPL) ** -0.5                     # GeV^-1
    ms_over_rootg = MEW * math.sqrt(MPL * Rs)  # GeV
    Ms = ms_over_rootg * math.sqrt(gs)
    R = (MPL**2 / Ms**8) ** (1/6)              # GeV^-1
    S = math.log(MPL / MEW)
    return dict(Rsing_GeVinv=Rs, Rsing_m=gev_inv_to_m(Rs), inv_Rsing_GeV=1/Rs,
                Ms_over_rootgs=ms_over_rootg, Ms=Ms, R_GeVinv=R, R_m=gev_inv_to_m(R),
                mKK_GeV=1/R, MsR=Ms*R, Sgeom=S, eS=math.exp(-S), VolSigma=gs*S,
                R_over_Rsing=R/Rs, quartic=MH**2/(2*V**2))

if __name__ == "__main__":
    for gs in (0.4, 1e-6*1.0):
        print("gs =", gs)
        for k, v in benchmark(gs).items(): print(f"  {k:16s} {v:.6g}")
    gs_TeV = (1e3)**2 / (MEW**2 * MPL * (V*MPL)**-0.5)
    print("g_s needed for M_s = 1 TeV:", gs_TeV)
    b = 1.24e-26
    print("lattice bound 1/b [GeV]:", HBARC / b)
