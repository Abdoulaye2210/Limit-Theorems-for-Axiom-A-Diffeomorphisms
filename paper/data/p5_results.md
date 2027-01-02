# Part V: verification of the numerical values

| Where | Quantity | Printed | Computed | Verdict |
|---|---|---|---|---|
| Sec. 10 | p_00 + p_01 = 1 and (phi/sqrt5, 1/(phi sqrt5)) is stationary |  | SymPy, exact | OK |
| Sec. 10.1 | at s = 0: (lambda+1)/(lambda+2) = phi/sqrt5 and lambda(lambda+1)/(lambda+2)^3 = 1/(5 sqrt5) |  | SymPy, exact | OK |
| Sec. 10.1, (10.1) | mean phi/sqrt5 | 0.7236... | 0.723606797749979 | OK |
| Sec. 10.1, (10.1) | sigma^2 = 1/(5 sqrt5) | 0.08944... | 0.0894427190999916 | OK |
| Sec. 10.1, (10.1) | sigma = 5^{-3/4} | 0.2990... | 0.299069756244244 | OK |
| Sec. 10.1 | second eigenvalue of the transition matrix is -phi^{-2} |  | SymPy: [1, -3/2 + sqrt(5)/2] | OK |
| Sec. 10.1 | Cov(psi, psi o sigma^k) = mu([0]) mu([1]) (-phi^{-2})^k, k = 0..7 |  | SymPy, exact matrix powers | OK |
| Sec. 10.1 | sigma^2 = mu([0]) mu([1]) (1 - phi^{-2})/(1 + phi^{-2}) = (1/5) phi/(phi^2+1) = 1/(5 sqrt5) |  | SymPy, exact | OK |
| Sec. 10.1 | rate of decay of correlations phi^{-2} | 0.3819... | 0.381966011250105 | OK |
| Sec. 10.1 | S_2 psi - 2 mean = 1 - 2 phi/sqrt5 = -1/sqrt5 on the orbit of (01)^infty |  | SymPy, exact | OK |
| Sec. 10.1, (10.2) | I_psi(phi/sqrt5) = 0 |  | SymPy, 40 digits | OK |
| Sec. 10.1 | I_psi''(phi/sqrt5) = 1/sigma^2 = 5 sqrt5 |  | SymPy, 40 digits | OK |
| Sec. 10.1 | I_psi(1/2) = I_psi(1) = log phi (H = 0 at both ends) |  | SymPy limits | OK |
| Table 2 | I_psi(0.9) | 0.1673 | 0.167262938800875 | OK |
| Table 2 | I_psi(0.6) | 0.0993 | 0.0993033240827158 | OK |
| Sec. 10.2 | w(0) = -1/(5 phi^2), w(1) = 1/5 solve w - L w = L(psi - mean) with int w = 0 |  | SymPy: [{w1: -3/10 + sqrt(5)/10, w2: 1/5}] | OK |
| Sec. 10.2 | m = 1/(phi sqrt5) on [00], 0 on [01], -1/sqrt5 on [10] |  | SymPy, exact | OK |
| Sec. 10.2 | L m = 0 |  | SymPy: (Lm)(0) = p_00 m(00) + p_01 m(10), (Lm)(1) = m(01) | OK |
| Sec. 10.2 | int m^2 dmu_0 = 1/(5 sqrt5) |  | SymPy, exact | OK |
| Sec. 10.2 | K_psi = 1/sqrt5, b_psi = 2 //w// = 2/5, exponent 1/(2 K^2) = 5/2 |  | SymPy, exact | OK |
| Sec. 10.3 | log-space recursion agrees with a 50-digit recursion for n = 100 |  | max |difference of logs| = 4.3e-14 (c = 50..100) | OK |
| Sec. 10.3 | the distributions sum to 1 and have mean n phi/sqrt5 |  | n = 100, 400, 1600, 6400 | OK |
| Table 2 | n = 100: D_n | 0.0709 | 0.0708572598871162 | OK |
| Table 2 | n = 100: sqrt(n) D_n | 0.709 | 0.708572598871162 | OK |
| Table 2 | n = 100: -(1/n) log Leb{N_n >= 0.9 n} | 0.1841 | 0.184143009104368 | OK |
| Table 2 | n = 100: -(1/n) log Leb{N_n <= 0.6 n} | 0.1133 | 0.113312293128196 | OK |
| Table 2 | n = 400: D_n | 0.0355 | 0.0355306428276767 | OK |
| Table 2 | n = 400: sqrt(n) D_n | 0.711 | 0.710612856553533 | OK |
| Table 2 | n = 400: -(1/n) log Leb{N_n >= 0.9 n} | 0.1732 | 0.173184348270818 | OK |
| Table 2 | n = 400: -(1/n) log Leb{N_n <= 0.6 n} | 0.1045 | 0.104468896311446 | OK |
| Table 2 | n = 1600: D_n | 0.0178 | 0.0177687385606998 | OK |
| Table 2 | n = 1600: sqrt(n) D_n | 0.711 | 0.710749542427991 | OK |
| Table 2 | n = 1600: -(1/n) log Leb{N_n >= 0.9 n} | 0.1692 | 0.169174461309406 | OK |
| Table 2 | n = 1600: -(1/n) log Leb{N_n <= 0.6 n} | 0.1010 | 0.101023331646678 | OK |
| Table 2 | n = 6400: D_n | 0.0089 | 0.00889180477507839 | OK |
| Table 2 | n = 6400: sqrt(n) D_n | 0.711 | 0.711344382006271 | OK |
| Table 2 | n = 6400: -(1/n) log Leb{N_n >= 0.9 n} | 0.1678 | 0.167848994335425 | OK |
| Table 2 | n = 6400: -(1/n) log Leb{N_n <= 0.6 n} | 0.0998 | 0.0998413378730309 | OK |
| Sec. 10.3 | 1/(2 sigma sqrt(2 pi)) | 0.6669... | 0.666971955659108 | OK |
| Sec. 10.3 | the rates of Table 2 exceed I_psi(0.9) and I_psi(0.6) and decrease to them |  | printed values | OK |
| Sec. 10.3 | concentration rate (5/2)(t - mean)^2 at t = 0.9 | 0.078 | 0.0777864045000421 | OK |
| Sec. 10.3 | concentration rate (5/2)(t - mean)^2 at t = 0.6 | 0.038 | 0.0381966011250105 | OK |
| Sec. 10.3 (after Figure 3) | the quadratic approximation lies below I_psi at 0.6 and above it at 0.9 |  | 0.08541 < 0.099303; 0.17394 > 0.16726 | OK |
| Sec. 10.3 (after Figure 3) | the concentration exponent (5/2)(t - mean)^2 lies below I_psi on (1/2, 1) |  | 499 grid points | OK |
| Sec. 10.3 | 1/log phi | 2.078... | 2.07808692123503 | OK |
| Sec. 10.3 | mu_0([0^l]) = phi^{2-l}/sqrt5 |  | SymPy, l = 1..8 | OK |
| Sec. 10.3 | C_BE for theta = 1/2 (Part I, Remark 12.6) | 1.2 · 10<sup>53</sup> | 1.16204959991471e+53 | OK |
| Sec. 10.3 | C_* gamma_*/(1 - gamma_*) for theta = 1/2 | 1.06 · 10<sup>13</sup> | 10581665929440.3 | OK |
| Figure 3(a) | the three curves (rate function, quadratic approximation, concentration exponent), 303 points |  | max deviation 0.000050 (4 decimals printed) | OK |
| Figure 3(a) | the exact rates for n = 100 (41 points) and n = 1600 (41 points), t = 0.55, 0.56, ..., 0.95 |  | max deviation 0.0000048 (5 decimals printed) | OK |
| Figure 3(b) | point probabilities for n = 100 (23 points) and n = 400 (47 points), and the normal density (161 points) |  | max deviation 0.0000049 (5 decimals printed) | OK |
| Figure 3(a) | the exact rates lie above the rate function, and those for n = 1600 are closer to it |  | for the 41 values of t | OK |
| Figure 3(a) | differences to the rate function for n = 100 (41 points) and n = 1600 (41 points) |  | max deviation 0.0000050 (5 decimals printed) | OK |
| Figure 3(b) | differences to the normal density for n = 100 (23 points) and n = 400 (47 points) |  | max deviation 0.0000049 (5 decimals printed) | OK |
| Figure 1 | P_G(s) = log((e^(-0.8 s) + e^(2 s))/2) (76 points), I_G (113 points), (t - 0.6)^2/3.92 (57 points) |  | max deviation 0.00005 (4 decimals printed) | OK |
| Figure 1 | mean 0.6, sigma^2 = 1.96, I_G(t_-) = I_G(t_+) = log 2, and P_G'' <= sigma^2 |  | (t_- + t_+)/2 = 0.6, ((t_+ - t_-)/2)^2 = 1.96; P_G'' = 2.8^2 p(1-p) <= 1.96 | OK |
| Figure 1 | asymptotes: lines through (0, -log 2) with slopes -0.8 and 2 |  | endpoints (-2.3, 1.1469) and (1.45, 2.2069) | OK |
| Figures 4 and 5 | the distributions for n = 25, 50, 200, 800, 3200 sum to 1 and have mean n phi/sqrt5 |  | log-space recursion | OK |
| Figure 4(a) | n = 25: D_n | 0.13795 | 0.137953409627601 | OK |
| Figure 4(b) | n = 25: sqrt(n) D_n | 0.6898 | 0.689767048138005 | OK |
| Figure 4(a) | n = 50: D_n | 0.09949 | 0.0994883884019885 | OK |
| Figure 4(b) | n = 50: sqrt(n) D_n | 0.7035 | 0.703489140883672 | OK |
| Figure 4(a) | n = 100: D_n | 0.07086 | 0.0708572598871162 | OK |
| Figure 4(b) | n = 100: sqrt(n) D_n | 0.7086 | 0.708572598871162 | OK |
| Figure 4(a) | n = 200: D_n | 0.04998 | 0.0499816314687417 | OK |
| Figure 4(b) | n = 200: sqrt(n) D_n | 0.7068 | 0.706847010926284 | OK |
| Figure 4(a) | n = 400: D_n | 0.03553 | 0.0355306428276767 | OK |
| Figure 4(b) | n = 400: sqrt(n) D_n | 0.7106 | 0.710612856553533 | OK |
| Figure 4(a) | n = 800: D_n | 0.02510 | 0.025098916863064 | OK |
| Figure 4(b) | n = 800: sqrt(n) D_n | 0.7099 | 0.709904572572397 | OK |
| Figure 4(a) | n = 1600: D_n | 0.01777 | 0.0177687385606998 | OK |
| Figure 4(b) | n = 1600: sqrt(n) D_n | 0.7107 | 0.710749542427991 | OK |
| Figure 4(a) | n = 3200: D_n | 0.01257 | 0.0125739982894624 | OK |
| Figure 4(b) | n = 3200: sqrt(n) D_n | 0.7113 | 0.711292756568552 | OK |
| Figure 4(a) | n = 6400: D_n | 0.00889 | 0.00889180477507839 | OK |
| Figure 4(b) | n = 6400: sqrt(n) D_n | 0.7113 | 0.711344382006271 | OK |
| Figure 5 | n = 25: -(1/n) log Leb{N_n >= 0.9 n} | 0.24897 | 0.248971221730751 | OK |
| Figure 5 | n = 25: -(1/n) log Leb{N_n <= 0.6 n} | 0.13137 | 0.131370011532318 | OK |
| Figure 5 | n = 50: -(1/n) log Leb{N_n >= 0.9 n} | 0.19441 | 0.194406884480321 | OK |
| Figure 5 | n = 50: -(1/n) log Leb{N_n <= 0.6 n} | 0.12107 | 0.121067726168337 | OK |
| Figure 5 | n = 100: -(1/n) log Leb{N_n >= 0.9 n} | 0.18414 | 0.184143009104368 | OK |
| Figure 5 | n = 100: -(1/n) log Leb{N_n <= 0.6 n} | 0.11331 | 0.113312293128196 | OK |
| Figure 5 | n = 200: -(1/n) log Leb{N_n >= 0.9 n} | 0.17739 | 0.177394301839168 | OK |
| Figure 5 | n = 200: -(1/n) log Leb{N_n <= 0.6 n} | 0.10795 | 0.107949320461532 | OK |
| Figure 5 | n = 400: -(1/n) log Leb{N_n >= 0.9 n} | 0.17318 | 0.173184348270818 | OK |
| Figure 5 | n = 400: -(1/n) log Leb{N_n <= 0.6 n} | 0.10447 | 0.104468896311446 | OK |
| Figure 5 | n = 800: -(1/n) log Leb{N_n >= 0.9 n} | 0.17065 | 0.170654139300608 | OK |
| Figure 5 | n = 800: -(1/n) log Leb{N_n <= 0.6 n} | 0.10231 | 0.102313216691886 | OK |
| Figure 5 | n = 1600: -(1/n) log Leb{N_n >= 0.9 n} | 0.16917 | 0.169174461309406 | OK |
| Figure 5 | n = 1600: -(1/n) log Leb{N_n <= 0.6 n} | 0.10102 | 0.101023331646678 | OK |
| Figure 5 | n = 3200: -(1/n) log Leb{N_n >= 0.9 n} | 0.16833 | 0.168326831978818 | OK |
| Figure 5 | n = 3200: -(1/n) log Leb{N_n <= 0.6 n} | 0.10027 | 0.100271242749545 | OK |
| Figure 5 | n = 6400: -(1/n) log Leb{N_n >= 0.9 n} | 0.16785 | 0.167848994335425 | OK |
| Figure 5 | n = 6400: -(1/n) log Leb{N_n <= 0.6 n} | 0.09984 | 0.0998413378730309 | OK |
| Figures 4 and 5 | every figure shows the nine values n = 25, 50, ..., 6400 |  | [9, 9, 9, 9] | OK |
| Sec. 10.3 (after Table 2) | the products sqrt(n) D_n lie between 0.689 and 0.712 and stay above 1/(2 sigma sqrt(2 pi)) |  | min 0.689767, max 0.711344, 1/(2 sigma sqrt(2 pi)) = 0.666972 | OK |
| Figure 4 | the dotted line 1/(2 sigma sqrt(2 pi)) | 0.66697 | 0.666971955659108 | OK |
| Figure 5 | the limit I_psi(0.9) | 0.167263 | 0.167262938800875 | OK |
| Figure 5 | the limit I_psi(0.6) | 0.099303 | 0.0993033240827158 | OK |
| Sec. 10.3 (after Table 2) | the exponential rates of the two events decrease with n and stay above I_psi(0.9) and I_psi(0.6) |  | n = 25, ..., 6400 | OK |
| Sec. 10.3 (after Table 2) | for n >= 400: n(rate - I_psi(0.9)) - (1/2) log n lies in [-0.632, -0.627] and n(rate - I_psi(0.6)) - (1/2) log n in [-0.939, -0.929] |  | 400: -0.6272, -0.9295, 800: -0.6293, -0.9344, 1600: -0.6304, -0.9369, 3200: -0.6310, -0.9381, 6400: -0.6313, -0.9387 | OK |

101 checks: 101 OK, 0 to look at.
