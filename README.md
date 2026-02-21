# PROJECT GLASS-HOUND
**// SENTINEL INTELLIGENCE DISPATCH // OPEN SOURCE REGISTRY**

**System Objective:** Ingest, align, and execute Bayesian inference on historical and modern FITS astronomical telemetry to calculate the posterior probability of non-natural transient phenomena.

Project GLASS-HOUND is an astronomical data analysis pipeline designed to compare historical photographic plate surveys (e.g., POSS-I from the 1950s) with modern digital control images. By rigorously cross-referencing these epochs, the engine isolates high-confidence, non-natural transient phenomena that appeared in historical skies but are absent today.

---

## I. Core Methodology & Features

The pipeline executes a strict, multi-stage filtration protocol to eliminate noise, artifacts, and known natural phenomena:

* **Telemetry Ingestion & Spatial Alignment:** 
    * Loads historical and modern FITS files via `astropy.io.fits`.
    * Deploys `reproject` to strictly align the World Coordinate System (WCS) of the older epoch with the modern control, ensuring absolute pixel-to-pixel spatial matching.
* **Background Subtraction:** 
    * Applies the `photutils.background.Background2D` estimator.
    * Calculates and strips uneven emulsion noise and localized sky background gradients characteristic of 1950s glass photographic plates.
* **Transient Isolation:** 
    * Computes the delta between the aligned 1950s matrix and the modern control array.
    * Flags surviving discrete point sources with a Signal-to-Noise Ratio (SNR) > 5 as "Candidate Transients."
* **Bayesian Probability Modeling:** 
    * Calculates the posterior probability ($P(A|D)$) that a transient source is an artificial anomaly.
    * **PSF Constraints:** Fits a 2D Gaussian profile to the Point Spread Function (PSF). If a candidate matches a cosmic ray strike (extreme narrow FWHM) or film defect (irregular residual error), the mathematical probability is collapsed to a near-zero floor (0.0010).

---

## II. Deployment Environments

We provide two reproducible environments to run the GLASS-HOUND crucible. 

### Option 1: Docker (Recommended)
The cleanest deployment. Ensures all system-level `astropy` and `numpy` C-extensions compile without host-machine friction.

```bash
docker build -t glass-hound .
docker run --rm -v $(pwd)/data:/app/data glass-hound
```

### Option 2: Local Python Environment
For local execution, exact dependencies are pinned in `requirements.txt`.

```bash
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

---

## III. Execution & Data Provenance
The GLASS-HOUND pipeline operates on a "Trust but Verify" model.

**Method A: Local Archive Ingestion**
If utilizing the official data release, place the FITS files in the `data/` directory. The engine will prioritize local telemetry:
* `data/XE325_POSS1_1950_transients.fits`
* `data/Control_POSS2_modern.fits`

```bash
python analyze_transients.py
```

**Method B: Live MAST Extraction**
To ensure absolute, verifiable provenance, bypass local files and pull raw telemetry directly from the government MAST archive via SkyView:

```bash
python analyze_transients.py --force-download
```

**The "Prove It" Notebook**
For peers, academics, or skeptics wanting to step through the Bayesian filter block-by-block, launch the interactive environment:

```bash
jupyter notebook prove_it_bayesian_crucible.ipynb
```

---

## IV. The Kodak Caveat & The 16% Survivor
The GLASS-HOUND engine recognizes an 83.19% probability that anomalies like Target XE 325 are the result of radioactive fallout contamination (the "Kodak Ghost" effect from atomic testing). The engine specifically models the PSF of $\beta$-decay events from isotopes like Cerium-141 to distinguish emulsion fogging from true optical light-paths.

However, the remaining 16.8% is not a margin of error—it is a *Survivor Metric*. The engine's inability to definitively categorize Target XE 325 as a defect makes it a statistically critical data point. In standard academia, a 16% probability is dismissed. In OSINT, a 16% chance that orbital space was occupied seven years prior to Sputnik is a structural threat to the historical baseline.

---

## V. Cross-Plate Correlator (Stereo-Imaging)
To mathematically annihilate the localized "Kodak Ghost" hypothesis, we deploy Stereo-Imaging. POSS-I fields were shot in Red/Blue pairs minutes apart. A radioactive micro-detonation on the Red plate cannot physically manifest on the Blue plate.

The standalone `cross_plate_correlator.py` module executes this verification. Pass the Red and Blue FITS negative paths; the script natively extracts transients, cross-references WCS coordinates, and calculates exact spatial distances.

If an anomaly corroborates across both physical plates within expected LEO orbital offset limits, the engine triggers a **Bayesian Probability Jump**. This boosts the posterior probability $P(A|D)$ to near-certainty (99.99%) and outputs a `VERIFIED SURVIVOR` status.

---

## VI. Intelligence Output
The system streams diagnostic telemetry to the terminal via Sentinel Network CLI formatting. Surviving candidates generate a classified report logging:

* Right Ascension (RA)
* Declination (Dec)
* Signal-to-Noise Ratio (SNR)
* Bayesian Posterior Probability ($P(A|D)$)

Conclusive evidence is rendered to the `data/` directory:
* `data/residual_anomalies.fits`: Raw FITS cutouts of high-probability anomalies.
* `data/GLASS_HOUND_Target_XE325.png`: High-contrast, tactical PNG rendering of the isolated signal.

---

Distributed under the MIT License.
