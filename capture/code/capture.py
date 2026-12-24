"""Table of the section "Numerical illustration". Not part of the proof.

usage: python capture.py EPS OMEGA_MIN [T]

i psi_t + (1-eps^2) psi_xx + eps^2 psi_xxxx + |psi|^2 psi - g |psi|^4 psi = 0, g = 0.18, psi(0) = u_0.
1. direct simulation (Strang splitting, absorbing layer); records the mass in |x|<10;
2. lambda(omega) and M(omega) from the modified equation; omega is read from the mass by inverting M;
3. solution of M'(omega) omega' = -Gamma(omega), without fitting."""
import sys
import numpy as np
from scipy.fft import fft, ifft
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from cubic_quintic import lam

G = 0.18
TIMES = (50, 100, 150, 300, 600, 1200)


def u0(x):
    return 2 / np.sqrt(1 + np.sqrt(1 - 16 * G / 3) * np.cosh(2 * x))


def simulate(eps, T, length=50., n=900, dt=1e-3, absorb=14.):
    """masses {t: M} in |x|<10"""
    x = (np.arange(n) - n // 2) * length / n
    q = 2 * np.pi * np.fft.fftfreq(n, length / n)
    symbol = (1 + q * q) * (1 - (eps * q)**2) - 1
    half = np.exp(-.5j * symbol * dt) * (abs(q) < 1.9 / eps)
    depth = np.maximum(0, abs(x) - .28 * length) / (.22 * length)
    damp = np.exp(-dt * absorb / eps * depth**3)
    psi = u0(x) + 0j
    centre = abs(x) < 10
    marks = {int(round(t / dt)): t for t in TIMES if t <= T}
    out = {}
    for i in range(1, max(marks) + 1):
        psi = ifft(half * fft(psi))
        a = abs(psi)**2
        psi = ifft(half * fft(psi * np.exp(1j * dt * (a - G * a * a)) * damp))
        if i in marks:
            out[marks[i]] = (abs(psi[centre])**2).sum() * length / n
    return out


def scale(eps, w):
    """L(k)+w = w (1+a1 kappa^2)(1-a2 kappa^2), k = sqrt(w) kappa; returns a1 and eps' = sqrt(a2/a1)"""
    s = 1 - eps**2
    a2 = (-s + np.sqrt(s * s + 4 * eps**2 * w)) / 2
    return a2 + s, np.sqrt(a2 / (a2 + s))


def family(eps, w):
    """lambda (in scaled variables) and the mass of u_w"""
    a1, e1 = scale(eps, w)
    l, _, _, u, k = lam(e1, G * w, h=.07, kmax=18., full=True)
    return l, np.sqrt(w * a1) * 2 * np.pi * (u**2).sum() * (k[1] - k[0])


def main(eps, wmin, T):
    ws = np.linspace(wmin, 1.02, 15)
    values = [family(eps, w) for w in ws]
    S = CubicSpline(ws, [v[0] for v in values])
    M = CubicSpline(ws, [v[1] for v in values])
    zeros = [brentq(S, a, b) for a, b in zip(ws[:-1], ws[1:]) if S(a) * S(b) < 0]
    print(f'eps={eps} g={G} clean waves at omega =', *[f'{z:.4f}' for z in zeros], flush=True)

    def read(mass):
        return brentq(lambda w: M(w) - mass, wmin, 1.02)

    def slope(w):
        a1, e1 = scale(eps, w)
        gamma = 8 * np.pi**2 * e1 * S(w)**2 / (2 * (1 + e1**2))
        return -w * np.sqrt(w * a1) * gamma / M(w, 1)

    x = np.linspace(-30, 30, 6001)
    w = read((u0(x)**2).sum() * .01)
    dt, law = .05, {}
    for i in range(1, int(T / dt) + 1):
        w += dt * slope(w + dt * slope(w) / 2)
        if round(i * dt, 6) in TIMES:
            law[round(i * dt)] = float(w)
    for t, mass in simulate(eps, T).items():
        print(f't={t:5d}  simulation {read(mass):.4f}  law {law[t]:.4f}')


if __name__ == '__main__':
    main(float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 1200.)
