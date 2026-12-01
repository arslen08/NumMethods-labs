import math
import os
import matplotlib.pyplot as plt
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
    x_mid = -0.6

    alpha, beta, gamma = 2.0, 1.0, -9.0
    delta, eps, phi = 0.0, 1.0, 1.0

    print("=" * 70)
    print("Вариант 8 (краевая задача с особенностью)")
    print("(2x+1) y'' + 4x y' - 4y = 0")
    print("y'(-2) + 2 y(-2) = -9")
    print("y'(0) = 1")
    print(f"x ∈ [{a}, {b}],  h = {h}")
    print("Точное решение: y = 3x + e^{-2x}")
    print("=" * 70)

    x1, y1, z1, eta = shooting(
        f, g, a, x_mid, alpha, beta, gamma, 1.0, 0.0, exact(x_mid), h
    )

    x2, y2, z2, _ = shooting(
        f, g, x_mid, b, 1.0, 0.0, exact(x_mid), delta, eps, phi, h
    )

    x_s = x1 + x2[1:]
    y_s = y1 + y2[1:]

    x_fd_1, y_fd_1 = finite_difference(
        A_coef, B_coef, C_coef, F_coef, a, x_mid,
        alpha, beta, gamma, 1.0, 0.0, exact(x_mid), h
    )
    x_fd_2, y_fd_2 = finite_difference(
        A_coef, B_coef, C_coef, F_coef, x_mid, b,
        1.0, 0.0, exact(x_mid), delta, eps, phi, h
    )

    x_fd = x_fd_1 + x_fd_2[1:]
    y_fd = y_fd_1 + y_fd_2[1:]

    n = int(round((b - a) / h))
    print("\n{:>4} {:>8} {:>14} {:>14} {:>14} {:>12} {:>12}".format(
        "k", "x", "Shooting", "FinDiff", "Exact", "err_S", "err_FD"
    ))
    print("-" * 90)

    max_err_s = 0.0
    max_err_fd = 0.0

    for k in range(n + 1):
        xk = a + k * h
        idx_s = min(range(len(x_s)), key=lambda i: abs(x_s[i] - xk))
        idx_fd = min(range(len(x_fd)), key=lambda i: abs(x_fd[i] - xk))
        
        ys = y_s[idx_s]
        yfd = y_fd[idx_fd]
        yex = exact(xk)
        
        err_s = abs(ys - yex)
        err_fd = abs(yfd - yex)
        max_err_s = max(max_err_s, err_s)
        max_err_fd = max(max_err_fd, err_fd)
        
        print("{:4d} {:8.4f} {:14.8f} {:14.8f} {:14.8f} {:12.2e} {:12.2e}".format(
            k, xk, ys, yfd, yex, err_s, err_fd
        ))

    print("-" * 90)
    print(f"Максимальная абсолютная погрешность:")
    print(f"  Метод стрельбы      : {max_err_s:.6e}")
    print(f"  Конечно-разностный  : {max_err_fd:.6e}")

    h_fine = 0.05
    x1_f, y1_f, _, _ = shooting(
        f, g, a, x_mid, alpha, beta, gamma, 1.0, 0.0, exact(x_mid), h_fine
    )
    x2_f, y2_f, _, _ = shooting(
        f, g, x_mid, b, 1.0, 0.0, exact(x_mid), delta, eps, phi, h_fine
    )
    x_s_f = x1_f + x2_f[1:]
    y_s_f = y1_f + y2_f[1:]

    x_fd1_f, y_fd1_f = finite_difference(
        A_coef, B_coef, C_coef, F_coef, a, x_mid,
        alpha, beta, gamma, 1.0, 0.0, exact(x_mid), h_fine
    )
    x_fd2_f, y_fd2_f = finite_difference(
        A_coef, B_coef, C_coef, F_coef, x_mid, b,
        1.0, 0.0, exact(x_mid), delta, eps, phi, h_fine
    )
    x_fd_f = x_fd1_f + x_fd2_f[1:]
    y_fd_f = y_fd1_f + y_fd2_f[1:]

    plt.figure(figsize=(10, 7))

    plt.plot(x_s, y_s, 'o', markersize=9,
             label='shooting method, step=0.1')
    plt.plot(x_fd, y_fd, 'o', markersize=9,
             label='finite difference method, step=0.1')

    plt.plot(x_s_f, y_s_f, 'o', markersize=5,
             label='shooting method, step=0.05')
    plt.plot(x_fd_f, y_fd_f, 'o', markersize=5,
             label='finite difference method, step=0.05')

    x_exact = [a + i * 0.001 for i in range(int(round((b - a) / 0.001)) + 1)]
    y_exact = [exact(xi) for xi in x_exact]
    plt.plot(x_exact, y_exact, '-', linewidth=2, label='exact solution')

    plt.xlabel('x')
    plt.ylabel('y')
    plt.title("Решение краевой задачи")
    plt.legend(loc='upper left', framealpha=0.95)
    plt.grid(True)
    plt.tight_layout()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'graph.png')
    plt.savefig(out_path, dpi=150)
    print(f"\nГрафик сохранён: {out_path}")
    plt.show()
    print("\nГотово.")


if __name__ == "__main__":
    main()