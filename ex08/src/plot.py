#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_errors(base):
    p = os.path.join(base, 'output', 'errors.csv')
    if not os.path.exists(p):
        return
    data = np.genfromtxt(p, delimiter=',', names=True)
    h = data['h']
    err = data['error_L2']
    pe = data['Pe']

    plt.figure(figsize=(6, 4))
    plt.loglog(h, err, 'o-')
    for i in range(len(h)):
        plt.text(h[i], err[i], 'Pe=%.3g' % pe[i])
    plt.xlabel('h')
    plt.ylabel('L2 error')
    plt.title('Convection-diffusion FEM: error vs h')
    plt.grid(True, which='both')
    plt.tight_layout()
    plt.savefig(os.path.join(base, 'output', 'errors.png'), dpi=150)
    plt.close()


def plot_pe5(base):
    p_std = os.path.join(base, 'output', 'solution_Pe5_standard.csv')
    p_sd = os.path.join(base, 'output', 'solution_Pe5_streamline.csv')
    if not (os.path.exists(p_std) and os.path.exists(p_sd)):
        return

    d_std = np.genfromtxt(p_std, delimiter=',', names=True)
    d_sd = np.genfromtxt(p_sd, delimiter=',', names=True)

    plt.figure(figsize=(7, 4))
    plt.plot(d_std['x'], d_std['u_exact'], 'k-', lw=2, label='exact')
    plt.plot(d_std['x'], d_std['u_num'], 'r--', label='standard Galerkin')
    plt.plot(d_sd['x'], d_sd['u_num'], 'b-.', label='streamline diffusion (c\'=1)')
    plt.xlabel('x')
    plt.ylabel('u')
    plt.title('Pe=5: standard vs streamline diffusion')
    plt.grid(True)
    plt.legend(loc='best')
    plt.tight_layout()
    plt.savefig(os.path.join(base, 'output', 'pe5_compare.png'), dpi=150)
    plt.close()


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    plot_errors(base)
    plot_pe5(base)


if __name__ == '__main__':
    main()
