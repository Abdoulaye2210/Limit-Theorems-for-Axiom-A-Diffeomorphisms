"""The constants of Part I, Remark 12.6 (theta = 1/2, standard aperture), shared by the scripts of Parts I and V.

constants(N, M, var0, h_norm, psi0_norm, xi2) returns D, C_*, 1 - gamma_*, epsilon_phi, C_BE,
2 log(4/3)/epsilon_phi^2, gamma_* and kappa, computed with the formulas collected in Part I,
Remarks 2.3 and 12.6 and formula (10.7), for a potential with N symbols, mixing time M,
var_0(phi) = var0, the norms ||h_phi|| and ||psi_0||, and the asymptotic variance xi2.
"""
from mpmath import mp, mpf, exp, log, tanh, sqrt

mp.dps = 50


def constants(N, M, var0, h_norm, psi0_norm, xi2):
    th = mpf(1) / 2
    a_ = 2 / (1 - th)
    D_ = N ** (M - 1) * exp(M * var0 + th * a_)
    Del = 2 * log(D_) + 2 * log((3 + th) / (1 - th))
    kap = tanh(Del / 4)
    C0 = 10 * D_ * Del * exp(Del)
    Cs = 8 * D_ ** 2 * 2 * C0
    g0 = max(th, kap ** (mpf(1) / M))
    gs = sqrt(g0)
    eps = log(1 + (1 - gs) / (6 * Cs * D_ ** 2 * 3))
    rho = (1 + gs) / 2
    R0 = 3 * Cs / (1 - gs)
    s0 = eps / (2 * psi0_norm)
    C3 = 2 * log(mpf(4) / 3) / (2 * s0) ** 3
    C4 = mpf(7) / 6 * (1 - rho) * R0 ** 2 * D_ ** 2 * 3 * h_norm * psi0_norm
    xi = sqrt(xi2)
    d1 = min(s0, xi2 / (4 * C3))
    CBE = 2 * C4 / (sqrt(mp.pi) * xi) + 4 * C3 / (sqrt(mp.pi) * xi ** 3) + \
        4 * R0 * C4 * d1 / (mp.pi * sqrt(2 * exp(1) * log(1 / rho))) + 24 / (mp.pi * sqrt(2 * mp.pi) * d1 * xi)
    return {'D': D_, 'C_*': Cs, '1-gamma_*': 1 - gs, 'eps': eps, 'C_BE': CBE, 'quad': 2 * log(mpf(4) / 3) / eps ** 2,
            'gamma_*': gs, 'kappa': kap}
