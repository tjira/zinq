# Zinq

Zinq is a scientific computing library written in the Zig programming language. It computes the electronic structure of molecules and simulates the motion of their nuclei with classical and quantum dynamics. The code stays close to the underlying mathematics and physics.

The code is meant to be readable and modifiable by both newcomers to molecular simulations and experienced developers. All methods are implemented within Zinq. Only the molecular integrals (Libint), the exchange–correlation functionals (Libxc), and the dense linear algebra (OpenBLAS) come from established libraries.

## Structure of the Documentation

The documentation is organized into five main sections to help you find the information you need.

* **Getting Started** explains how to install Zinq, how to run calculations from JSON input files, and how to use the interactive molecular viewer.
* **Command-Line Tools** describes the subcommands that run common tasks without an input file, such as Hartree–Fock calculations, matrix operations, line plots, and the viewer.
* **Examples** walks through complete calculations, from energies and geometry optimizations to molecular dynamics, wavepackets, and scattering cross sections.
* **Theory** derives the equations of the implemented methods. It covers electronic structure, molecular properties, classical and quantum dynamics, and numerical methods.
* **API Reference** documents the public functions and types of the Zinq source code.
