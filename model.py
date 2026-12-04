"""Illustrative conductance-based neuron; not fitted to dopamine-neuron data."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DT = 0.02  # ms
TIME = np.arange(0, 600, DT)
FACTORS = (0.5, 1.0, 1.5, 2.0)


def sigmoid(x):
    return 1 / (1 + np.exp(-np.clip(x, -60, 60)))


def simulate(factor):
    # Reduced Hodgkin-Huxley-style model, units mV, ms, uF/cm², mS/cm².
    voltage = np.empty_like(TIME)
    calcium_current = np.zeros_like(TIME)
    v = -65.0
    h = sigmoid(-(v + 55) / 7)
    n = sigmoid((v + 35) / 10)
    for i, time in enumerate(TIME):
        voltage[i] = v
        m = sigmoid((v + 35) / 7.8)
        activation = sigmoid((v + 25) / 7)
        sodium = 35 * m**3 * h * (v - 55)
        potassium = 9 * n**4 * (v + 90)
        leak = 0.15 * (v + 65)
        calcium = factor * 0.35 * activation**2 * (v - 120)
        calcium_current[i] = calcium
        stimulus = 3.0 if 100 <= time < 500 else 0.0
        h += DT * (sigmoid(-(v + 55) / 7) - h) / 3
        n += DT * (sigmoid((v + 35) / 10) - n) / 5
        v += DT * (stimulus - sodium - potassium - leak - calcium)
    if not np.isfinite(voltage).all():
        raise RuntimeError('Simulation became unstable')
    crossings = np.flatnonzero((voltage[:-1] < 0) & (voltage[1:] >= 0)) + 1
    spikes = TIME[crossings]
    count = np.count_nonzero((spikes >= 100) & (spikes < 500))
    pulse = (TIME >= 100) & (TIME < 500)
    inward_charge = np.sum(-calcium_current[pulse]) * DT
    return voltage, calcium_current, count, count / 0.4, inward_charge


def main():
    output = Path('results')
    output.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout='constrained')
    summary = []
    for factor in FACTORS:
        voltage, current, count, rate, charge = simulate(factor)
        label = f'{factor:.1f}× baseline'
        axes[0, 0].plot(TIME, voltage, label=label, linewidth=0.8)
        axes[0, 1].plot(TIME, -current, label=label, linewidth=0.8)
        summary.append((factor, count, rate, charge))
    for axis in axes[0]:
        axis.axvspan(100, 500, color='gray', alpha=0.1)
        axis.set_xlabel('Time (ms)')
        axis.legend(fontsize=8)
    axes[0, 0].set_ylabel('Membrane potential (mV)')
    axes[0, 1].set_ylabel('Inward Ca current (µA/cm²)')
    axes[1, 0].bar(FACTORS, [row[2] for row in summary], width=0.32)
    axes[1, 0].set_ylabel('Stimulus firing rate (Hz)')
    axes[1, 1].bar(FACTORS, [row[3] for row in summary], width=0.32)
    axes[1, 1].set_ylabel('Integrated inward Ca current (nC/cm²)')
    for axis in axes[1]:
        axis.set_xlabel('Caᵥ1.2 conductance / baseline')
        axis.set_xticks(FACTORS)
    fig.suptitle('Illustrative CACNA1C conductance sensitivity simulation')
    fig.savefig(output / 'simulation.png', dpi=180)
    plt.close(fig)
    with (output / 'summary.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['conductance_factor', 'spikes', 'firing_rate_hz', 'inward_charge_nc_cm2'])
        writer.writerows(summary)
    for row in summary:
        print(f'{row[0]:.1f}×: {row[1]} spikes, {row[2]:.2f} Hz, {row[3]:.2f} nC/cm²')


if __name__ == '__main__':
    main()
