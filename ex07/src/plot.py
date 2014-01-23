#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    p = os.path.join(base, 'output', 'errors.csv')
    if not os.path.exists(p):
        return
    data = np.genfromtxt(p, delimiter=',', names=True)
    h = data['h']
    err = data['error_L2']

    plt.figure(figsize=(6, 4))
    plt.loglog(h, err, 'o-')
    plt.xlabel('h = max element size')
    plt.ylabel('L2 error')
    plt.title('Poisson FEM: error vs h')
    plt.grid(True, which='both')
    plt.tight_layout()
    plt.savefig(os.path.join(base, 'output', 'errors.png'), dpi=150)
    plt.close()


if __name__ == '__main__':
    main()
