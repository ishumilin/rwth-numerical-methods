#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt


def plot_case(base, csv_path, out_png, title):
    data = np.genfromtxt(csv_path, delimiter=',', names=True)
    x = data['x']
    u = data['u']
    plt.figure(figsize=(7, 4))
    plt.plot(x, u, 'b-')
    plt.xlabel('x')
    plt.ylabel('u(x,T)')
    plt.title(title)
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close()


def main():
    base = os.path.dirname(os.path.dirname(__file__))
    out = os.path.join(base, 'output')
    if not os.path.isdir(out):
        return

    for fn in sorted(os.listdir(out)):
        if fn.endswith('.csv') and fn.startswith('final_'):
            csv_path = os.path.join(out, fn)
            out_png = os.path.join(out, fn.replace('.csv', '.png'))
            title = fn.replace('_', ' ').replace('.csv', '')
            plot_case(base, csv_path, out_png, title)


if __name__ == '__main__':
    main()
