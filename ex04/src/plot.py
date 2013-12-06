#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_test1(base):
    p = os.path.join(base, 'output', 'test1_errors.csv')
    if not os.path.exists(p):
        return
    data = np.genfromtxt(p, delimiter=',', names=True)
    N = data['N']
    e_lf = data['err_LF']
    e_lw = data['err_LW']

    plt.figure(figsize=(6, 4))
    plt.loglog(N, e_lf, 'o-', label='Lax-Friedrichs')
    plt.loglog(N, e_lw, 's-', label='Lax-Wendroff')
    plt.xlabel('N')
    plt.ylabel('error (L2 discrete)')
    plt.title('Advection, smooth test: error vs N')
    plt.grid(True, which='both')
    plt.legend(loc='best')
    plt.tight_layout()
    plt.savefig(os.path.join(base, 'output', 'test1_errors.png'), dpi=150)
    plt.close()


def plot_test2(base):
    p_lf = os.path.join(base, 'output', 'test2_step_LF.csv')
    p_lw = os.path.join(base, 'output', 'test2_step_LW.csv')
    if not (os.path.exists(p_lf) and os.path.exists(p_lw)):
        return
    d_lf = np.genfromtxt(p_lf, delimiter=',', names=True)
    d_lw = np.genfromtxt(p_lw, delimiter=',', names=True)

    x = d_lf['x']
    u_exact = d_lf['u_exact']

    plt.figure(figsize=(7, 4))
    plt.plot(x, u_exact, 'k-', lw=2, label='exact')
    plt.plot(x, d_lf['u_num'], 'r--', label='LF')
    plt.plot(x, d_lw['u_num'], 'b-.', label='LW')
    plt.xlabel('x')
    plt.ylabel('u(x,T)')
    plt.title('Advection, discontinuous test (step)')
    plt.grid(True)
    plt.legend(loc='best')
    plt.tight_layout()
    plt.savefig(os.path.join(base, 'output', 'test2_step.png'), dpi=150)
    plt.close()


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    plot_test1(base)
    plot_test2(base)


if __name__ == '__main__':
    main()
