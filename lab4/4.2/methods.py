from typing import Callable, List, Tuple


def rk4_system(f, g, x0, y0, z0, h, n):
    x = [x0]
    y = [y0]
    z = [z0]
    for _ in range(n):
        xk, yk, zk = x[-1], y[-1], z[-1]
        K1 = h * f(xk, yk, zk)
        L1 = h * g(xk, yk, zk)
        K2 = h * f(xk + h/2, yk + K1/2, zk + L1/2)
        L2 = h * g(xk + h/2, yk + K1/2, zk + L1/2)
        K3 = h * f(xk + h/2, yk + K2/2, zk + L2/2)
        L3 = h * g(xk + h/2, yk + K2/2, zk + L2/2)
        K4 = h * f(xk + h, yk + K3, zk + L3)
        L4 = h * g(xk + h, yk + K3, zk + L3)
        x.append(xk + h)
        y.append(yk + (K1 + 2*K2 + 2*K3 + K4)/6)
        z.append(zk + (L1 + 2*L2 + 2*L3 + L4)/6)
    return x, y, z


def shooting(f, g, a, b, alpha, beta, gamma, delta, eps, phi, h, 
            eta0 = 0.0, eta1 = 1.0, tol = 1e-10, max_iter = 40):
    n = int(round((b - a) / h))

    def solve_cauchy(eta: float):
        z_a = eta
        y_a = (gamma - beta * z_a) / alpha
        return rk4_system(f, g, a, y_a, z_a, h, n)

    x, y0, z0 = solve_cauchy(eta0)
    Phi0 = delta * y0[-1] + eps * z0[-1] - phi

    x, y1, z1 = solve_cauchy(eta1)
    Phi1 = delta * y1[-1] + eps * z1[-1] - phi

    eta_prev, Phi_prev = eta0, Phi0
    eta_curr, Phi_curr = eta1, Phi1

    for _ in range(max_iter):
        if abs(Phi_curr - Phi_prev) < 1e-16:
            break
        eta_next = eta_curr - Phi_curr * (eta_curr - eta_prev) / (Phi_curr - Phi_prev)
        x, y, z = solve_cauchy(eta_next)
        Phi_next = delta * y[-1] + eps * z[-1] - phi
        if abs(Phi_next) < tol:
            return x, y, z, eta_next
        eta_prev, Phi_prev = eta_curr, Phi_curr
        eta_curr, Phi_curr = eta_next, Phi_next

    return x, y, z, eta_curr


def finite_difference(A_coef, B_coef, C_coef, F_coef, a, b, alpha, beta, gamma, delta, eps, phi, h):
    n = int(round((b - a) / h))
    x = [a + i * h for i in range(n + 1)]

    Mat = [[0.0] * (n + 1) for _ in range(n + 1)]
    rhs = [0.0] * (n + 1)

    if abs(beta) < 1e-14:
        Mat[0][0] = 1.0
        rhs[0] = gamma / alpha
    else:
        Mat[0][0] = alpha - beta / h
        Mat[0][1] = beta / h
        rhs[0] = gamma

    for i in range(1, n):
        xi = x[i]
        Ai = A_coef(xi)
        Bi = B_coef(xi)
        Ci = C_coef(xi)
        Fi = F_coef(xi)
        Mat[i][i - 1] = Ai / h**2 - Bi / (2 * h)
        Mat[i][i]     = -2 * Ai / h**2 + Ci
        Mat[i][i + 1] = Ai / h**2 + Bi / (2 * h)
        rhs[i] = Fi

    if abs(eps) < 1e-14:
        Mat[n][n] = 1.0
        rhs[n] = phi / delta
    else:
        Mat[n][n - 1] = -eps / h
        Mat[n][n]     = delta + eps / h
        rhs[n] = phi

    y = tridiagonal_solve(Mat, rhs)
    return x, y


def tridiagonal_solve(A: List[List[float]], d: List[float]) -> List[float]:
    n = len(d)
    a = [0.0] * n
    b = [0.0] * n
    c = [0.0] * n
    for i in range(n):
        b[i] = A[i][i]
        if i > 0:
            a[i] = A[i][i - 1]
        if i < n - 1:
            c[i] = A[i][i + 1]

    c_ = [0.0] * n
    d_ = [0.0] * n
    c_[0] = c[0] / b[0]
    d_[0] = d[0] / b[0]
    for i in range(1, n):
        denom = b[i] - a[i] * c_[i - 1]
        c_[i] = (c[i] / denom) if i < n - 1 else 0.0
        d_[i] = (d[i] - a[i] * d_[i - 1]) / denom

    y = [0.0] * n
    y[n - 1] = d_[n - 1]
    for i in range(n - 2, -1, -1):
        y[i] = d_[i] - c_[i] * y[i + 1]
    return y