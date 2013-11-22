#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_solution(csv_path, out_png, title):
    data = np.genfromtxt(csv_path, delimiter=',', names=True)
    x = data['x']
    y_num = data['y_num']
    y_exact = data['y_exact']

    plt.figure(figsize=(7, 4))
    plt.plot(x, y_exact, 'k-', label='exact')
    plt.plot(x, y_num, 'r--', label='Crank-Nicolson')
    plt.xlabel('x')
    plt.ylabel('u(x,T)')
    plt.title(title)
    plt.grid(True)
    plt.legend(loc='best')
    plt.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close()


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    out_dir = os.path.join(base, 'output')

    for N in [20, 200]:
        csv_path = os.path.join(out_dir, 'solution_N%d.csv' % N)
        out_png = os.path.join(out_dir, 'solution_N%d.png' % N)
        if os.path.exists(csv_path):
            plot_solution(csv_path, out_png, 'Heat equation Crank-Nicolson, N=%d' % N)


if __name__ == '__main__':
    main()
