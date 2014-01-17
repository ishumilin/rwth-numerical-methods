#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_fields(csv_path, out_png, title):
    data = np.genfromtxt(csv_path, delimiter=',', names=True)
    x = data['x']
    rho = data['rho']
    u = data['u']
    p = data['p']

    plt.figure(figsize=(10, 7))
    ax1 = plt.subplot(3, 1, 1)
    ax1.plot(x, rho, 'b-')
    ax1.set_ylabel('density')
    ax1.grid(True)

    ax2 = plt.subplot(3, 1, 2)
    ax2.plot(x, u, 'r-')
    ax2.set_ylabel('velocity')
    ax2.grid(True)

    ax3 = plt.subplot(3, 1, 3)
    ax3.plot(x, p, 'k-')
    ax3.set_xlabel('x')
    ax3.set_ylabel('pressure')
    ax3.grid(True)

    plt.suptitle(title)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(out_png, dpi=150)
    plt.close()


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    out_dir = os.path.join(base, 'output')

    for flux in ['llf', 'roe']:
        for N in [100, 1000]:
            csv_path = os.path.join(out_dir, 'final_%s_N%d.csv' % (flux, N))
            out_png = os.path.join(out_dir, 'final_%s_N%d.png' % (flux, N))
            if os.path.exists(csv_path):
                plot_fields(csv_path, out_png, 'Shock tube: %s flux, N=%d' % (flux, N))


if __name__ == '__main__':
    main()
