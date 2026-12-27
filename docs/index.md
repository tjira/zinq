# Zinq

Zinq is a scientific computing library written in the Zig programming language. It implements methods of molecular electronic structure theory, quantum chemistry, and time-dependent quantum dynamics, with the aim of keeping the code close to the underlying mathematics and physics.

The code is meant to be readable and modifiable by both newcomers to molecular simulations and experienced developers. Every method, from the self-consistent field to perturbation and multiconfigurational theories, is implemented within Zinq, while the molecular integrals (Libint), exchange–correlation functionals (Libxc), and dense linear algebra (OpenBLAS) are taken from established libraries.

## Structure of the Documentation

The documentation is organized into five main sections to help you find the information you need.

* **Getting Started** explains how to install Zinq, how to run calculations from JSON input files, and how to use the interactive molecular viewer.
* **Command-Line Tools** describes the subcommands that run common tasks directly from the command line, such as Hartree–Fock and Møller–Plesset calculations, molecular integrals, matrix operations, Fourier transforms, prime numbers, line plots, and the viewer.
* **Examples** walks through complete calculations, from electronic structure energies and geometry optimizations to ab initio molecular dynamics, nonadiabatic dynamics, wavepacket propagation, and scattering cross sections.
* **Theory** describes the implemented methods, including Hartree–Fock, density functional, perturbation, configuration interaction, and multiconfigurational theories, molecular properties such as gradients, optimized geometries, vibrational frequencies, and populations, classical, nonadiabatic, and quantum dynamics, and the numerical tools that support them.
* **API Reference** documents the public functions and types of the Zinq source code.
