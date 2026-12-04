# CACNA1C neuronal activity simulation

Standalone computational companion to the research proposal **Effects of CRISPR-Mediated Modulation of CACNA1C Expression on Dopaminergic Neuron Activity: Implications for Bipolar Disorder**.

## Research question

How does changing modeled CaV1.2 conductance affect neuronal firing in response to fixed excitatory input? The proposal predicts increased firing with increased expression; the simulation tests a simplified conductance-level version of that prediction.

## Run on GitHub (including iPad)

1. Extract this ZIP in Files, then create a repository on GitHub.
2. Upload `model.py`, `requirements.txt`, and `README.md` to the repository root (Add file → Upload files; use desktop website if needed).
3. Choose Add file → Create new file. Name it `.github/workflows/simulate.yml`, copy the contents of the included workflow of that name into the editor, and commit it. Hidden folders may not show in the iPad Files app, so a visible copy is provided as `github-workflow.txt`.
4. Open Actions → Run neuron simulation → Run workflow (or open the automatically triggered run). Once green, open the run and download the `neuron-results` artifact. Extract it for `simulation.png` and `summary.csv`.

For local execution using Python 3.11+, run `python -m pip install -r requirements.txt` and `python model.py` from the project folder.

## Model and assumptions

A reduced Hodgkin–Huxley-style single-compartment model integrates sodium, potassium, leak and L-type calcium currents using explicit Euler integration (0.02 ms time step). A 400 ms current pulse is identical across conditions. Maximum modeled calcium channel conductance is multiplied by 0.5, 1, 1.5 or 2. All other model parameters are held constant. Parameters are illustrative, not fitted to experimental dopamine-neuron recordings. A spike is an upward crossing of 0 mV. Firing rate equals spike count divided by stimulus duration. Integrated inward calcium current represents electrical charge per area, not intracellular calcium concentration.

The conductance multiplier is a hypothetical proxy for altered functional channel abundance; the model does not simulate CRISPR molecular mechanisms, gene expression measurements, dopamine release, behavior or bipolar disorder itself. A validated dopaminergic model and experimental measurements are required to establish biological relevance. Outcomes can differ from the original hypothesis because of interacting ionic currents. Do not infer therapeutic effects from the simulated data.

## Outputs

`results/simulation.png` contains voltage traces, modeled inward calcium current, firing rates, and integrated calcium current. `results/summary.csv` contains numerical results. A locally generated example is included. The workflow regenerates these files on each run.

## Scientific context

- Psychiatric GWAS Consortium Bipolar Disorder Working Group (2011). Large-scale genome-wide association analysis of bipolar disorder identifies a new susceptibility locus near ODZ4. https://pmc.ncbi.nlm.nih.gov/articles/PMC3637176/
- Hodgkin, A. L., & Huxley, A. F. (1952). A quantitative description of membrane current and its application to conduction and excitation in nerve. https://doi.org/10.1113/jphysiol.1952.sp004764 (conceptual modeling framework; this implementation uses illustrative parameters).
