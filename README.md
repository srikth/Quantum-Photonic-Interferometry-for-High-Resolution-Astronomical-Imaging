# Quantum Photonic Interferometry for High-Resolution Astronomical Imaging

### Quantum-Assisted Optical Interferometry | Quantum Photonics | Computational Astrophysics

[![Python](https://img.shields.io/badge/Python-3.x-blue.svg)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243.svg)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-Visualization-orange.svg)](https://matplotlib.org/)
[![Research](https://img.shields.io/badge/Project-Computational%20Research-purple.svg)]()

## Overview

This project investigates the potential of quantum-assisted photonic interferometry for high-resolution astronomical imaging. It develops a numerical simulation framework to compare conventional direct optical detection, quantum-assisted measurements using a Greenberger–James–Cummings (GJC) measurement model, and heterodyne detection.

The central motivation is to investigate whether quantum-assisted measurement strategies can help preserve astronomical interference information over long baselines, particularly under photon loss, weak-source conditions, and measurement noise.

A synthetic astronomical scene consisting of an unequal-brightness binary star system surrounded by a faint extended ring is used to evaluate interferometric visibility measurements and image reconstruction.

The simulation combines quantum optical measurement probabilities, complex visibility estimation, telescope-array geometry, Fourier-domain sampling, photon statistics, and image reconstruction.

## Scientific Objectives

- Investigate quantum-assisted optical interferometry for astronomical observations.
- Model two-photon interference and quantum-assisted visibility measurements.
- Compare direct detection, quantum-assisted detection, and heterodyne detection.
- Examine the influence of photon loss and baseline length on measurement noise.
- Simulate telescope-array geometry and UV-plane coverage.
- Reconstruct astronomical images from noisy complex visibility measurements.
- Evaluate image reconstruction quality using correlation and visibility RMSE.
- Explore the potential application of quantum photonics to future astronomical interferometers.

## Physical and Computational Framework

### 1. Synthetic Astronomical Source

A synthetic astronomical scene is constructed using:

- A primary stellar source.
- A secondary star with lower brightness.
- A faint extended circular emission ring.

The sky brightness distribution is represented by a two-dimensional intensity field.

The source model provides a controlled environment for evaluating the recovery of compact astronomical structures under different measurement schemes.

### 2. Quantum-Assisted Interferometric Measurements

The quantum-assisted measurement framework uses a two-photon GJC-inspired measurement model.

The astronomical photon is represented by a two-station coherence matrix:

\[
\rho=\frac{1}{2}
\begin{pmatrix}
1 & \gamma^*\\
\gamma & 1
\end{pmatrix}
\]

where \(\gamma\) represents the complex astronomical visibility.

An ancillary photon is introduced in a phase-dependent superposition:

\[
|d\rangle =
\frac{1}{\sqrt{2}}
\left(|A\rangle+e^{i\delta}|B\rangle\right)
\]

The two-photon interference probabilities are evaluated using bosonic exchange amplitudes.

The correlated and anticorrelated detection probabilities are used to estimate the real and imaginary components of the complex visibility.

The model incorporates a 50% measurement success probability and an illustrative entanglement visibility factor of 0.90.

### 3. Telescope Array and UV Coverage

A simulated six-telescope array is used to generate interferometric baselines.

The telescope positions are distributed within a specified array radius, and the baselines are rotated to simulate Earth-rotation synthesis.

The resulting UV coverage determines the spatial-frequency sampling available for image reconstruction.

The Fourier measurement operator is:

\[
V(u,v)=
\iint I(l,m)
e^{-2\pi i(ul+vm)}
\,dl\,dm
\]

where:

- \(I(l,m)\) is the sky brightness distribution.
- \(u,v\) are spatial-frequency coordinates.
- \(V(u,v)\) is the complex visibility.

### 4. Photon Statistics and Measurement Noise

Three measurement strategies are investigated.

**Direct detection**

The direct-detection model incorporates baseline-dependent transmission:

\[
\eta(B)=e^{-B/L_{\mathrm{att}}}
\]

where \(B\) represents baseline length and \(L_{\mathrm{att}}\) is the illustrative optical-link attenuation length.

**Quantum-assisted detection**

The quantum-assisted scheme incorporates a fixed measurement success probability and an effective visibility factor associated with the shared entangled resource.

**Heterodyne detection**

Heterodyne measurements are modelled using complex Gaussian noise under a weak-source approximation.

The three approaches are compared through their estimated visibility errors and baseline-dependent noise behaviour.

### 5. Astronomical Image Reconstruction

Complex visibility measurements are transformed into image-domain estimates using a Fourier-based reconstruction procedure.

A CLEAN-inspired iterative algorithm is implemented to identify dominant image components and subtract the corresponding point-spread-function contributions.

The reconstructed images are subsequently smoothed to facilitate comparison with the reference sky model.

Reconstruction quality is evaluated using:

\[
\mathrm{RMSE}=
\sqrt{
\frac{1}{N}
\sum_{i=1}^{N}
|\hat{V}_i-V_i|^2
}
\]

and image correlation:

\[
r=\operatorname{corr}
(I_{\mathrm{reconstructed}},
I_{\mathrm{reference}})
\]

## Simulation Parameters

| Parameter | Value |
|---|---:|
| Telescope count | 6 |
| Sky image resolution | 96 × 96 pixels |
| Field of view | 8 mas |
| Optical wavelength | 600 nm |
| Photon count | 4,000 per baseline per time sample |
| Array radius | 120 m |
| UV sampling intervals | 15 |
| Optical attenuation length | 100 m |
| Entanglement visibility | 0.90 |
| Quantum measurement success probability | 0.50 |
| Astronomical source strength parameter | 0.01 |

These values are simulation assumptions rather than measurements from an operational astronomical instrument.

## Results and Visualizations

The simulation produces a six-panel visualization comparing the reference sky, UV coverage, visibility noise, and reconstructed images.

### 1. Reference Astronomical Scene

The synthetic binary-star system and faint extended ring provide the reference brightness distribution against which the reconstructed images are evaluated.

### 2. UV-Plane Coverage

The six-telescope configuration generates spatial-frequency samples through baseline combinations and simulated Earth-rotation synthesis.

### 3. Baseline-Dependent Visibility Noise

The simulation compares the approximate visibility noise of direct, quantum-assisted, and heterodyne detection.

The direct-detection noise increases with baseline length under the adopted exponential attenuation model, while the quantum-assisted and heterodyne noise curves are approximately constant under their respective simplified assumptions.

### 4. Reconstructed Astronomical Images

The resulting image correlation values are:

| Detection scheme | Image correlation |
|---|---:|
| Direct detection | 0.98 |
| Quantum-assisted detection | 0.98 |
| Heterodyne detection | 0.90 |

The simulated results demonstrate that both direct and quantum-assisted approaches recover the principal structures of the synthetic binary source, while the heterodyne reconstruction exhibits greater image degradation under the selected noise assumptions.

These correlations describe this particular synthetic simulation and should not be interpreted as universal performance guarantees.

## Technologies and Libraries

- **Python** – Numerical simulation and computational modelling.
- **NumPy** – Complex-valued calculations, matrix operations, photon statistics, and Fourier-domain computations.
- **Matplotlib** – Scientific visualization and reconstruction plots.

## Installation

Clone the repository:

```bash
git clone https://github.com/srikth/Quantum-Photonic-Interferometry-for-High-Resolution-Astronomical-Imaging.git
```

Navigate into the project:

```bash
cd Quantum-Photonic-Interferometry-for-High-Resolution-Astronomical-Imaging
```

Install dependencies:

```bash
pip install numpy matplotlib
```

## Execution

Run the simulation:

```bash
python main.py
```

The program performs the quantum two-photon consistency check, generates the synthetic astronomical scene, calculates UV coverage, simulates the three detection approaches, reconstructs the images, and generates the visualization.

The output figure is saved as:

```text
interferometry_results.png
```

## Applications and Research Relevance

Potential research applications include:

- Quantum-enhanced astronomical interferometry.
- High-angular-resolution optical astronomy.
- Quantum photonic sensing and measurement.
- Long-baseline optical interferometry.
- Quantum-assisted astronomical imaging.
- Weak-light astronomical signal detection.
- Future space-based optical telescope networks.
- Quantum technologies for observational astrophysics.

## Research Significance

This project brings together concepts from quantum optics, photonic measurement theory, astronomical interferometry, and computational imaging.

By comparing three different measurement strategies within a common simulated astronomical observation framework, it provides a computational environment for investigating the relationship between photon statistics, optical losses, quantum-assisted measurements, and image reconstruction.

The work also highlights the importance of carefully modelling measurement assumptions when evaluating potential quantum advantages in weak-light astronomical applications.

## Limitations

- The astronomical scene is synthetic rather than observational.
- The telescope array is simulated rather than hardware-based.
- Optical losses and entanglement visibility are represented using simplified assumptions.
- The quantum-assisted model does not constitute an experimental demonstration of a complete quantum telescope network.
- The reconstruction algorithm is a simplified CLEAN-inspired implementation.
- The noise comparison does not establish a general quantum advantage across all observing conditions.

## Future Research Directions

- Incorporating realistic astronomical source models and observational datasets.
- Modelling atmospheric turbulence and adaptive optics.
- Investigating photon loss and decoherence in distributed quantum optical links.
- Extending the simulation to larger telescope arrays.
- Studying entanglement distribution over long-distance optical channels.
- Comparing alternative quantum-assisted interferometric measurement protocols.
- Implementing more advanced image reconstruction and Bayesian inference techniques.
- Investigating applications to space-based quantum optical interferometry.

## Author

**Srikanth Shanmugam**

Research interests: Quantum Science and Technology, Quantum Photonics, Computational Physics, Astronomy, Astrophysics, and Space Science.

- GitHub: https://github.com/srikth
- Portfolio: https://srikth.github.io

---

**Project classification:** Computational Research | Quantum Optics | Photonic Interferometry | Astronomical Imaging | Quantum-Assisted Sensing
