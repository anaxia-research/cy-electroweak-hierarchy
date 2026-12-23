"""de Sitter window for V(x) = x^n (A - B x + C x^2) and the Casimir threshold
for V_D(R) = A/R^4 + B R^2 + C - D/R^p."""
import math

def window(n):
    """Return (lower, upper) bounds on beta = B^2/(AC) for a de Sitter minimum."""
    return 4*n*(n+2)/(n+1)**2, 4.0

def minimum(n, A, B, C):
    disc = (n+1)**2*B**2 - 4*n*(n+2)*A*C
    if disc <= 0:
        return None
    xp = ((n+1)*B + math.sqrt(disc)) / (2*(n+2)*C)
    return xp, xp**n*(A - B*xp + C*xp**2)

def casimir_threshold(p, A, B):
    if p < 4:
        return math.inf
    if p == 4:
        return A
    return 24*A/(p*(p+2)) * (2*(p-4)*A/((p+2)*B))**((p-4)/6)

if __name__ == "__main__":
    lo, hi = window(6)
    print("n=6 window:", lo, hi, "= 192/49 =", 192/49, "relative width", 1-lo/hi)
    for beta in (3.9, 3.96, 4.0, 4.2):
        B = math.sqrt(beta)
        print(beta, minimum(6, 1.0, B, 1.0))
    print("D_c(10) with A=B=1:", casimir_threshold(10, 1, 1), "(A^2/5B = 0.2)")
