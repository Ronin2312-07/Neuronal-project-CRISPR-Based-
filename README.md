# Iyer et al. (2017) dopamine neuron model — attempted reconstruction

Independent educational reimplementation of the six-current, single-compartment model described in Iyer, R., Ungless, M. A., & Faisal, A. A. (2017). *Calcium-activated SK channels control firing regularity by modulating sodium channel availability in midbrain dopamine neurons*. Scientific Reports, 7, 5248. https://doi.org/10.1038/s41598-017-05578-5. Article licensed CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). The implementation is newly written and includes documented assumptions and modifications.

## Run in GitHub

Extract the archive and upload `model.cpp`, `run.py`, `requirements.txt`, and `README.md` into a new repository. Create `.github/workflows/simulate.yml` using the text from `github-workflow.txt`. Commit, go to Actions → Run reconstruction → Run workflow, and download the `reconstruction-results` artifact once the job completes. Locally, install Python, g++ (C++17) and run `pip install -r requirements.txt` then `python run.py`.

## Methods and discrepancies

- Six currents: fast sodium, delayed rectifier potassium, A-type potassium, L-type calcium, calcium-activated SK potassium, and leak. Using E values from Table 1 and the gating equations in Methods, a population Markov update simulates eight Na and five K states using binomial transitions with fixed 0.001 ms timestep. This is a first-order discrete approximation to the original stochastic simulator, Modigliani. A fixed seed enables repeatability. All channels are initially closed and available; first 2 s are excluded from spike counts.
- The printed density unit in Table 2 is cm^-2 but values are 12 and 6. We assume channels per µm² to obtain conductance densities of 14.4 and 1.2 mS/cm² from the listed 12 and 2 pS single-channel conductances. An assumed membrane area of 1000 µm² gives populations of 12000 and 6000. Specific capacitance is assumed 1 µF/cm².
- Table 1 lists calcium conductance as 5 mS/cm², while Figure 3 describes reduction from 15 to 5. The Figure 3 protocol is used here. SK conductance is initially 5 and reduced to 2.5 as an illustrative comparison. A-type conductance 4, leak 0.3 mS/cm². Inactivation and calcium activation signs in Eqs. 14 and 17 are interpreted using conventional decreasing inactivation and a -55 mV calcium activation midpoint; this is a modification of the printed expressions. Calcium feedback follows the form of Eqs. 20–21 with a Hill coefficient of four and half-activation at 0.2 µM. In the absence of a verified calcium volume and extrusion parameter, the influx coefficient is assumed 0.001 µM/(µA/cm²·ms), decay 0.01/ms. These are effective assumptions, not published estimates.
- Spikes are upward 0 mV crossings. Interval CV is standard deviation / mean; undefined if fewer than two intervals. No injected stimulus: the paper examined spontaneous activity. Six seconds are simulated per condition, with the last four analyzed.

## Replication status

The published Figure 3 reports approximately 3.6 Hz spontaneous firing for control, and ISI CV rising from 0.13 to 0.35 with L-type inhibition. The independent reconstruction has not been validated against that result. See generated summary and traces. A failure to reproduce is a result of this attempted implementation and uncertainty in its parameters, not a contradiction of the original paper. Do not treat these outputs as an exact reproduction or biological prediction. L-type current here is a combined current, not a selective CACNA1C/CaV1.2 current.

The included run produced zero threshold crossings after the warm-up in all three conditions (0 Hz; ISI CV undefined). Thus the published pacemaking result was **not reproduced** by this implementation. The original simulator configuration or additional parameter clarification is needed for a numerical replication.
