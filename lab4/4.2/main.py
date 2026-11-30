import math
from methods import shooting, finite_difference


def f(x, y, z):
    return z


def g(x, y, z):
    denom = 2 * x + 1
    if abs(denom) < 1e-8:
        return -2 * y          
    return (-4 * x * z + 4 * y) / denom


def A_coef(x):
    return 2 * x + 1


def B_coef(x):
    return 4 * x


def C_coef(x):
    return -4.0


def F_coef(x):
    return 0.0


def exact(x):
    return 3 * x + math.exp(-2 * x)


def main():
    a, b = -2.0, 0.0
    h = 0.1
    n = int(round((b - a) / h))

    alpha, beta, gamma = 2.0, 1.0, -9.0
    delta, eps, phi = 0.0, 1.0, 1.0

    print("=" * 70)
    print("Вариант 8 (краевая задача)")
    print("(2x+1) y'' + 4x y' - 4y = 0")
    print("y'(-2) + 2 y(-2) = -9")
    print("y'(0) = 1")
    print(f"x ∈ [{a}, {b}],  h = {h}")
    print("Точное решение: y = 3x + e^{-2x}")
    print("=" * 70)

    x_s, y_s, z_s, eta = shooting(
        f, g, a, b,
        alpha, beta, gamma,
        delta, eps, phi,
        h, eta0=-100.0, eta1=-110.0
    )

    x_fd, y_fd = finite_difference(
        A_coef, B_coef, C_coef, F_coef,
        a, b,
        alpha, beta, gamma,
        delta, eps, phi,
        h
    )

    h2 = 2 * h
    x_s2, y_s2, _, _ = shooting(
        f, g, a, b, alpha, beta, gamma, delta, eps, phi, h2,
        eta0=-100.0, eta1=-110.0
    )
    x_fd2, y_fd2 = finite_difference(
        A_coef, B_coef, C_coef, F_coef,
        a, b, alpha, beta, gamma, delta, eps, phi, h2
    )

    print("\n{:>4} {:>8} {:>14} {:>14} {:>14} {:>12} {:>12}".format(
        "k", "x", "Shooting", "FinDiff", "Exact", "err_S", "err_FD"
    ))
    print("-" * 90)

    for k in range(n + 1):
        xk = x_s[k]
        ys = y_s[k]
        yfd = y_fd[k]
        yex = exact(xk)
        err_s = abs(ys - yex)
        err_fd = abs(yfd - yex)
        print("{:4d} {:8.4f} {:14.8f} {:14.8f} {:14.8f} {:12.2e} {:12.2e}".format(
            k, xk, ys, yfd, yex, err_s, err_fd
        ))

    print("-" * 90)
    print(f"Найденный параметр стрельбы  eta = y'(a) ≈ {eta:.10f}")

    print("\nОценка погрешности методом Рунге–Ромберга (узлы шага 2h, p=2):")
    print("{:>4} {:>8} {:>14} {:>14}".format("k", "x", "RR_Shoot", "RR_FinDiff"))
    print("-" * 50)
    for i in range(len(y_s2)):
        xk = a + i * h2
        idx = 2 * i
        if idx < len(y_s):
            R_s = abs(y_s[idx] - y_s2[i]) / 3.0
            R_fd = abs(y_fd[idx] - y_fd2[i]) / 3.0
            print("{:4d} {:8.4f} {:14.6e} {:14.6e}".format(i, xk, R_s, R_fd))


if __name__ == "__main__":
    main()