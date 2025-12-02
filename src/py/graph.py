#!/usr/bin/env python3
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
import numpy as np

import config
import hsp
import get_infos

def plot_single_view(ax, bs: hsp.Blend_Score, polymers: tuple[hsp.Polymer]) -> None:
        for i in range(len(polymers)):
                u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 100), np.linspace(0, np.pi, 100))
                x = np.cos(u) * np.sin(v) * polymers[i].radius + polymers[i].center.dD
                y = np.sin(u) * np.sin(v) * polymers[i].radius + polymers[i].center.dP
                z = np.cos(v) * polymers[i].radius + polymers[i].center.dH
                color = plt.get_cmap('jet')(i / len(polymers))
                ax.plot_surface(x, y, z, color=color, alpha=0.15, label=f'Polymer {i+1}')

        ax.set_xlabel('dD')
        ax.set_ylabel('dP')
        ax.set_zlabel('dH')
        ax.set_xlim((0, 30))
        ax.set_ylim((0, 30))
        ax.set_zlim((0, 30))
        ax.set_box_aspect([1, 1, 1])
        ax.legend()

        if bs:
                label_parts = [
                    f"{round(bs.blend.amounts[i], 2)}% {bs.blend.solvents[i].name}"
                    for i in range(len(bs.blend.solvents))
                    if bs.blend.amounts[i] > 0
                ]
                label_text = " + ".join(label_parts)
                ax.scatter(bs.blend.point.dD, bs.blend.point.dP, bs.blend.point.dH, color='black', s=75, marker='x', label=label_text)
                ax.legend()
def plot_score(bs: hsp.Blend_Score, polymers: tuple[hsp.Polymer]):
        views = [(20, 20), (80, 20), (140, 20)]

        fig = plt.figure(figsize=(8, 8 * len(views)))
        for i, (azim, elev) in enumerate(views):
            ax = fig.add_subplot(len(views), 1, i + 1, projection='3d')
            ax.view_init(azim=azim, elev=elev)
            plot_single_view(ax, bs, polymers)
            ax.set_title(f'View {i + 1}')
        plt.tight_layout()
        canvas = FigureCanvas(fig)
        canvas.print_png(config.PLOT_FILE)

polymers = tuple(p for p in get_infos.read_polymers(config.POLYMERS_FILE))
bs = get_infos.read_blend_score(config.RESULTS_FILE)
plot_score(bs, polymers)
