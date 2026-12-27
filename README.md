<h1 align="center">Zinq</h1>

<h4 align="center">
  <a href="#Features">Features</a>
  ·
  <a href="#Molecular-Viewer">Viewer</a>
  ·
  <a href="#Plotting-and-Animation">Plotting</a>
  ·
  <a href="#Citation">Citation</a>
  ·
  <a href="https://tjira.github.io/zinq">Docs</a>
</h4>

<p align="center">
    <a href="https://github.com/tjira/zinq/pulse">
        <img src="https://img.shields.io/github/last-commit/tjira/zinq?style=for-the-badge"/>
    </a>
    <a href="https://github.com/tjira/zinq/blob/master/LICENSE">
        <img src="https://img.shields.io/github/license/tjira/zinq?style=for-the-badge"/>
    </a>
    <a href="https://github.com/tjira/zinq/actions/workflows/test.yml">
        <img src="https://img.shields.io/github/actions/workflow/status/tjira/zinq/test.yml?style=for-the-badge&label=test"/>
    </a>
    <a href="https://pypi.org/project/zinq">
        <img src="https://img.shields.io/pypi/v/zinq?style=for-the-badge"/>
    </a>
    <br>
    <a href="https://github.com/tjira/zinq">
        <img src="https://img.shields.io/github/languages/code-size/tjira/zinq?style=for-the-badge"/>
    </a>
    <a href="https://github.com/tjira/zinq">
        <img src="https://img.shields.io/endpoint?url=https://ghloc.vercel.app/api/tjira/zinq/badge?filter=.zig$,.c$,.cpp$,.h$,.hpp$,!lebedev_quadrature.zig$&style=for-the-badge&format=human"/>
    </a>
    <a href="https://github.com/tjira/zinq/stargazers">
        <img src="https://img.shields.io/github/stars/tjira/zinq?style=for-the-badge"/>
    </a>
    <a href="https://github.com/tjira/zinq/releases/latest">
        <img src="https://img.shields.io/github/downloads/tjira/zinq/total?style=for-the-badge"/>
    </a>
    <br>
</p>

<p align="center">
Lightweight Zig framework for electronic structure theory, quantum chemistry, and mathematical algorithms. Written from scratch, it favors simple design while relying on efficient algorithms.
</p>

## Features

Zinq provides tools for both time-independent and time-dependent quantum mechanical simulations.

### Time-Independent Quantum Mechanics

* **Electronic Structure & Correlation**  
  RHF/GHF (DIIS/RI/COSX), Kohn–Sham DFT (LDA/GGA/mGGA/hybrids), MPn (RI-MP2), CI, and SA-CASSCF.

* **Integrals, Derivatives & Vibrations**  
  Gaussian integrals, analytic gradients, numerical Hessians and couplings, and thermochemistry.

* **Geometry & Chemical Bonding**  
  Internal-coordinate BFGS, Mulliken/Löwdin populations, and Mayer/Wiberg bond orders.

### Time-Dependent Quantum Mechanics

* **Nonadiabatic Dynamics**  
  Fewest switches (FSSH), Landau–Zener, and Ehrenfest dynamics on model or ab initio surfaces.

* **Wavepacket & Classical Dynamics**  
  Split-operator wavepackets with spectra and flux, and thermostatted MD with Wigner sampling.

## Molecular Viewer

Zinq ships with an interactive molecular viewer that is built into the same executable. Start it with `zinq view`, optionally followed by an `.xyz` or `.cube` file. On Windows, the viewer also opens when you double-click the executable or open an `.xyz` or `.cube` file with it.

* **Visualization**  
  Molecules, XYZ trajectory playback, cube isosurfaces with HOMO/LUMO selection, and screenshots.

* **Measurement & Editing**  
  Distances, angles, and dihedrals, molecule building, automatic hydrogens, and UFF cleanup.

* **Calculations**  
  HF, DFT, MPn, CI, and CASSCF runs in the background that load optimized geometries and orbitals.

Press `F1` for the full list of keyboard and mouse shortcuts, `E` to enter the edit mode, and `F3` to set up a calculation. The viewer is available on Windows, macOS, and x86_64 glibc-based Linux builds.

## Plotting and Animation

Zinq turns its results into publication-ready plots without any external tools. Run `zinq plot` with one or more matrix files, such as `zinq plot POP.mat`, to explore them in an interactive window, animate wavefunctions, save PNG images for print, and more. See the [documentation](https://tjira.github.io/zinq/cli/plot) for all options.

## Citation

If you use Zinq in your research, please cite the project on [Zenodo](https://doi.org/10.5281/zenodo.18386143) using the following general BibTeX entry. If you are referring to a specific version, please visit the Zenodo page and download the corresponding citation there.

```bibtex
@software{ZinqJira2026,
    author    = {Tomáš Jíra},
    title     = {tjira/zinq},
    year      = 2026,
    publisher = {Zenodo},
    doi       = {10.5281/zenodo.18386143},
    url       = {https://doi.org/10.5281/zenodo.18386143},
}
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.

---

<p align="left">
    <a href="https://github.com/tjira/zinq">
        <img src="https://img.shields.io/badge/main-github-black?logo=github&style=for-the-badge"/>
    </a>
    <a href="https://gitea.com/tjira/zinq">
        <img src="https://img.shields.io/badge/mirror-gitea-green?logo=gitea&style=for-the-badge"/>
    </a>
    <a href="https://gitlab.com/tojira/zinq">
        <img src="https://img.shields.io/badge/mirror-gitlab-orange?logo=gitlab&style=for-the-badge"/>
    </a>
    <a href="https://codeberg.org/tjira/zinq">
        <img src="https://img.shields.io/badge/mirror-codeberg-blue?logo=codeberg&style=for-the-badge"/>
    </a>
</p>
