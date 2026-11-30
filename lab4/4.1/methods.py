from typing import Callable, List, Tuple
import math


def euler(f, g, x0, y0, z0, h, n):
    x = [x0]
    y = [y0]
    z = [z0]
    for k in range(n):
        xk, yk, zk = x[-1], y[-1], z[-1]
        y_next = yk + h * f(xk, yk, zk)
        z_next = zk + h * g(xk, yk, zk)
        x.append(xk + h)
        y.append(y_next)
        z.append(z_next)
    return x, y, z


def runge_kutta4(f, g, x0, y0, z0, h, n):
    x = [x0]
    y = [y0]
    z = [z0]
    for k in range(n):
        xk, yk, zk = x[-1], y[-1], z[-1]

        K1 = h * f(xk, yk, zk)
        L1 = h * g(xk, yk, zk)

        K2 = h * f(xk + h / 2, yk + K1 / 2, zk + L1 / 2)
        L2 = h * g(xk + h / 2, yk + K1 / 2, zk + L1 / 2)

        K3 = h * f(xk + h / 2, yk + K2 / 2, zk + L2 / 2)
        L3 = h * g(xk + h / 2, yk + K2 / 2, zk + L2 / 2)

        K4 = h * f(xk + h, yk + K3, zk + L3)
        L4 = h * g(xk + h, yk + K3, zk + L3)

        y_next = yk + (K1 + 2 * K2 + 2 * K3 + K4) / 6
        z_next = zk + (L1 + 2 * L2 + 2 * L3 + L4) / 6

        x.append(xk + h)
        y.append(y_next)
        z.append(z_next)
    return x, y, z


def adams4(f, g, x0, y0, z0, h, n):
    x, y, z = runge_kutta4(f, g, x0, y0, z0, h, 3)

    fy = [f(x[i], y[i], z[i]) for i in range(4)]
    fz = [g(x[i], y[i], z[i]) for i in range(4)]

    for k in range(3, n):
        y_next = y[k] + (h / 24.0) * (
            55 * fy[k] - 59 * fy[k - 1] + 37 * fy[k - 2] - 9 * fy[k - 3]
        )
        z_next = z[k] + (h / 24.0) * (
            55 * fz[k] - 59 * fz[k - 1] + 37 * fz[k - 2] - 9 * fz[k - 3]
        )
        x_next = x[k] + h

        x.append(x_next)
        y.append(y_next)
        z.append(z_next)

        fy.append(f(x_next, y_next, z_next))
        fz.append(g(x_next, y_next, z_next))

    return x, y, z


def runge_romberg(y_h, y_2h, p):
    err = []
    for i in range(len(y_2h)):
        
        idx = 2 * i
        if idx < len(y_h):
            R = (y_h[idx] - y_2h[i]) / (2**p - 1)
            err.append(abs(R))
        else:
            err.append(float("nan"))
    return err