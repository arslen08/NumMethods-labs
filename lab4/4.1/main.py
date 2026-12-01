import math
import os
import matplotlib.pyplot as plt
from methods import euler, runge_kutta4, adams4, runge_romberg


def f(x, y, z):
    return z


def g(x, y, z):
    return 4 * x * z - (4 * x * x - 3) * y + math.exp(x * x)


def exact(x):
    return (math.exp(x) + math.exp(-x) - 1.0) * math.exp(x * x)


def main():
    x0 = 0.0
    y0 = 1.0
    z0 = 0.0
    b = 1.0
    h = 0.1
    n = int(round((b - x0) / h))

    print("=" * 70)
    print("Вариант 8")
    print("y'' - 4x y' + (4x² - 3)y - e^{x²} = 0")
    print(f"y(0) = {y0},  y'(0) = {z0},  x ∈ [{x0}, {b}],  h = {h}")
    print("Точное решение: y = (e^x + e^{-x} - 1) e^{x²}")
    print("=" * 70)

    x_e, y_e, z_e = euler(f, g, x0, y0, z0, h, n)
    x_rk, y_rk, z_rk = runge_kutta4(f, g, x0, y0, z0, h, n)
    x_ad, y_ad, z_ad = adams4(f, g, x0, y0, z0, h, n)

    h2 = 2 * h
    n2 = n // 2
    _, y_e_2h, _ = euler(f, g, x0, y0, z0, h2, n2)
    _, y_rk_2h, _ = runge_kutta4(f, g, x0, y0, z0, h2, n2)
    _, y_ad_2h, _ = adams4(f, g, x0, y0, z0, h2, n2)

    err_rr_e = runge_romberg(y_e, y_e_2h, p=1)
    err_rr_rk = runge_romberg(y_rk, y_rk_2h, p=4)
    err_rr_ad = runge_romberg(y_ad, y_ad_2h, p=4)

    print("\n{:>4} {:>8} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12} {:>12}".format(
        "k", "x", "Euler", "RK4", "Adams4", "Exact", "err_E", "err_RK", "err_AD"
    ))
    print("-" * 105)

    for k in range(n + 1):
        xk = x_e[k]
        ye = y_e[k]
        yrk = y_rk[k]
        yad = y_ad[k]
        yex = exact(xk)

        err_e = abs(ye - yex)
        err_rk = abs(yrk - yex)
        err_ad = abs(yad - yex)

        print("{:4d} {:8.4f} {:12.8f} {:12.8f} {:12.8f} {:12.8f} {:12.2e} {:12.2e} {:12.2e}".format(
            k, xk, ye, yrk, yad, yex, err_e, err_rk, err_ad
        ))

    print("-" * 105)

    print("\nОценка погрешности методом Рунге–Ромберга (в узлах шага 2h):")
    print("{:>4} {:>8} {:>14} {:>14} {:>14}".format(
        "k", "x", "RR_Euler", "RR_RK4", "RR_Adams4"
    ))
    print("-" * 60)
    for i in range(n2 + 1):
        xk = x0 + i * h2
        print("{:4d} {:8.4f} {:14.6e} {:14.6e} {:14.6e}".format(
            i, xk, err_rr_e[i], err_rr_rk[i], err_rr_ad[i]
        ))

    plt.figure(figsize=(10, 7))

    plt.plot(x_e, y_e, 'o', label='Метод Эйлера', markersize=7)
    plt.plot(x_rk, y_rk, 'o', label='Метод Рунге-Кутты 4-го порядка', markersize=7)
    plt.plot(x_ad, y_ad, 'o', label='Метод Адамса 4-го порядка', markersize=7)

    h_fine = 0.05
    n_fine = int(round((b - x0) / h_fine))

    x_e_f, y_e_f, _ = euler(f, g, x0, y0, z0, h_fine, n_fine)
    x_rk_f, y_rk_f, _ = runge_kutta4(f, g, x0, y0, z0, h_fine, n_fine)
    x_ad_f, y_ad_f, _ = adams4(f, g, x0, y0, z0, h_fine, n_fine)

    plt.plot(x_e_f, y_e_f, '-', label='Эйлер, h = 0.05', linewidth=2)
    plt.plot(x_rk_f, y_rk_f, '-', label='Рунге-Кутта, h = 0.05', linewidth=2)
    plt.plot(x_ad_f, y_ad_f, '-', label='Адамс, h = 0.05', linewidth=2)

    x_exact = [x0 + i * 0.001 for i in range(int((b - x0) / 0.001) + 1)]
    y_exact = [exact(xi) for xi in x_exact]
    plt.plot(x_exact, y_exact, '-', label='Точное решение', linewidth=2)

    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Сравнение численных методов с точным решением')
    plt.legend(loc='upper left', framealpha=0.95)
    plt.grid(True)
    plt.tight_layout()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'graph.png')
    plt.savefig(out_path, dpi=150)
    print(f"\nГрафик сохранён: {out_path}")
    plt.show()


if __name__ == "__main__":
    main()