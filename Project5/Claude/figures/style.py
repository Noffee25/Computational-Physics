"""Shared matplotlib style for the report figures.

Typography matches the LaTeX body (Times via newtx  <->  STIX in matplotlib);
the palette continues the Part-1 figures (validated with the dataviz palette
checker: blue/red/green/amber/magenta pass; red-green pairs always carry a
second encoding -- marker or line style -- and amber is drawn heavier).
"""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

BLUE, RED, GREEN, AMBER, MAGENTA = '#2a78d6', '#e34948', '#008300', '#eda100', '#b5179e'
INK, GREY, LIGHT = '#222222', '#52514e', '#e5e5e5'
COL1 = 3.40      # inches, REVTeX single column
COL2 = 7.05      # inches, full page width

def setup():
    mpl.rcParams.update({
        'font.family': 'serif',
        'font.serif': ['STIXGeneral', 'STIX Two Text', 'Times New Roman', 'DejaVu Serif'],
        'mathtext.fontset': 'stix',
        'font.size': 8.5,
        'axes.labelsize': 8.5,
        'axes.titlesize': 8.5,
        'xtick.labelsize': 7.5,
        'ytick.labelsize': 7.5,
        'legend.fontsize': 7.2,
        'axes.linewidth': 0.6,
        'axes.edgecolor': INK,
        'axes.labelcolor': INK,
        'xtick.color': INK,
        'ytick.color': INK,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
        'xtick.minor.width': 0.4,
        'ytick.minor.width': 0.4,
        'xtick.major.size': 3.0,
        'ytick.major.size': 3.0,
        'xtick.minor.size': 1.7,
        'ytick.minor.size': 1.7,
        'xtick.direction': 'out',
        'ytick.direction': 'out',
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.grid': True,
        'grid.color': LIGHT,
        'grid.linewidth': 0.5,
        'axes.axisbelow': True,
        'lines.linewidth': 1.3,
        'lines.markersize': 3.2,
        'legend.frameon': False,
        'legend.handlelength': 1.8,
        'legend.borderaxespad': 0.3,
        'savefig.dpi': 300,
        'savefig.bbox': 'tight',
        'savefig.pad_inches': 0.02,
        'figure.dpi': 150,
        'pdf.fonttype': 42,
        'axes.formatter.use_mathtext': True,
    })

def save(fig, path_noext):
    """Save vector PDF (for LaTeX) and a PNG preview."""
    fig.savefig(str(path_noext) + '.pdf')
    fig.savefig(str(path_noext) + '.png', dpi=200)
    plt.close(fig)

def mark(ax, x, label=None, color=GREY, ls=':', lw=1.1, ytext=0.97, ha='left', dx=0.0, fontsize=7.0):
    """Vertical reference line with an optional rotated-free text label."""
    ax.axvline(x, color=color, ls=ls, lw=lw, zorder=1)
    if label:
        ax.text(x + dx, ytext, label, transform=ax.get_xaxis_transform(), ha=ha, va='top',
                fontsize=fontsize, color=color)

def panel_label(ax, s, x=-0.16, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')
