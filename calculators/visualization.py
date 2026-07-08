import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats


def _sample_size_for_power_ttest(effect_size, power, alpha=0.05):
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    z_beta = stats.norm.ppf(power)
    n = 2 * ((z_alpha + z_beta) / effect_size) ** 2
    return int(np.ceil(n))


def _power_for_sample_size_ttest(effect_size, n, alpha=0.05):
    ncp = effect_size * np.sqrt(n / 2)
    df = 2 * n - 2
    t_crit = stats.t.ppf(1 - alpha / 2, df)
    power = (1 - stats.nct.cdf(t_crit, df, ncp)
             + stats.nct.cdf(-t_crit, df, ncp))
    return power


def power_vs_sample_size(effect_sizes=(0.2, 0.5, 0.8),
                         n_max=400, alpha=0.05, figsize=(8, 5),
                         filename=None, dpi=300):
    n_values = np.arange(4, n_max + 1, 2)
    fig, ax = plt.subplots(figsize=figsize)
    labels = {"0.2": "Small (d = 0.20)", "0.5": "Medium (d = 0.50)",
              "0.8": "Large (d = 0.80)"}
    colors = ["#E74C3C", "#2E86C1", "#27AE60"]
    for es, color in zip(effect_sizes, colors):
        powers = [_power_for_sample_size_ttest(es, int(n), alpha) for n in n_values]
        ax.plot(n_values, powers, color=color, linewidth=2,
                label=labels.get(str(es), f"d = {es}"))
    ax.axhline(y=0.80, color="black", linestyle="--", linewidth=1,
               label="Target power (80%)")
    ax.set_xlabel("Sample Size per Group (n)", fontsize=12)
    ax.set_ylabel("Statistical Power (1 – β)", fontsize=12)
    ax.set_title("Power vs. Sample Size for Independent t-test",
                 fontsize=13, fontweight="bold")
    ax.set_ylim(0, 1.05)
    ax.set_xlim(0, n_max)
    ax.legend(frameon=True, fontsize=10)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    if filename:
        fig.savefig(filename, dpi=dpi)
    return fig


def power_vs_effect_size(sample_sizes=(20, 50, 100),
                         effect_size_range=(0.1, 1.0), alpha=0.05,
                         figsize=(8, 5), filename=None, dpi=300):
    es_values = np.linspace(effect_size_range[0], effect_size_range[1], 50)
    fig, ax = plt.subplots(figsize=figsize)
    colors = ["#E74C3C", "#2E86C1", "#27AE60"]
    for n, color in zip(sample_sizes, colors):
        powers = [_power_for_sample_size_ttest(es, n, alpha) for es in es_values]
        ax.plot(es_values, powers, color=color, linewidth=2,
                label=f"n = {n} per group")
    ax.axhline(y=0.80, color="black", linestyle="--", linewidth=1,
               label="Target power (80%)")
    ax.axvline(x=0.5, color="gray", linestyle=":", linewidth=0.8, alpha=0.5)
    ax.set_xlabel("Effect Size (Cohen's d)", fontsize=12)
    ax.set_ylabel("Statistical Power (1 – β)", fontsize=12)
    ax.set_title("Power vs. Effect Size for Independent t-test",
                 fontsize=13, fontweight="bold")
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=True, fontsize=10)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    if filename:
        fig.savefig(filename, dpi=dpi)
    return fig


def sample_size_vs_effect_size(power_levels=(0.80, 0.90),
                               effect_size_range=(0.2, 1.0), alpha=0.05,
                               figsize=(8, 5), filename=None, dpi=300):
    es_values = np.linspace(effect_size_range[0], effect_size_range[1], 50)
    fig, ax = plt.subplots(figsize=figsize)
    colors = ["#2E86C1", "#E74C3C"]
    linestyles = ["-", "--"]
    for power, color, ls in zip(power_levels, colors, linestyles):
        ns = [_sample_size_for_power_ttest(es, power, alpha) for es in es_values]
        ax.plot(es_values, ns, color=color, linewidth=2, linestyle=ls, label=f"1 \u2013 \u03b2 = {power:.0%}")
    ax.set_xlabel("Effect Size (Cohen's d)", fontsize=12)
    ax.set_ylabel("Required Sample Size per Group (n)", fontsize=12)
    ax.set_title("Required Sample Size vs. Effect Size",
                 fontsize=13, fontweight="bold")
    ax.legend(frameon=True, fontsize=10)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    if filename:
        fig.savefig(filename, dpi=dpi)
    return fig
