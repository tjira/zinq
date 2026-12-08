# Zinq

Zinq is a lightweight, high-performance scientific computing library written entirely from scratch in the Zig programming language. It is designed for molecular electronic structure theory, quantum chemistry simulations, and quantum time-dependent propagation dynamics. By prioritizing mathematical clarity, physical rigor, and optimal memory management, the library provides an accessible, transparent, and highly optimized codebase for researchers and developers working in scientific computing.

Whether you are a beginner looking to understand the core physics of molecular simulations or an expert developer looking for a fast, memory-safe library for quantum dynamics, Zinq is structured to be easy to read and modify. The codebase contains no hidden tricks, as every method, from the self-consistent field to complex perturbation theories, is implemented from first principles, with only the molecular integrals (Libint), exchange–correlation functionals (Libxc), and dense linear algebra (OpenBLAS) taken from established libraries.

## Structure of the Documentation

The documentation is organized into five main sections to help you find the information you need.

* **Getting Started** explains how to install Zinq, how to run calculations from JSON input files, and how to use the interactive molecular viewer.
* **Command-Line Tools** describes the subcommands that run common tasks directly from the command line, such as Hartree–Fock and Møller–Plesset calculations, molecular integrals, matrix operations, Fourier transforms, and the viewer.
* **Examples** walks through complete calculations, from electronic structure energies and geometry optimizations to ab initio molecular dynamics, nonadiabatic dynamics, wavepacket propagation, and scattering cross sections.
* **Theory** describes the implemented methods, including Hartree–Fock, density functional, perturbation, configuration interaction, and multiconfigurational theories, molecular properties such as gradients, optimized geometries, vibrational frequencies, and populations, classical, nonadiabatic, and quantum dynamics, and the numerical tools that support them.
* **API Reference** documents the public functions and types of the Zinq source code.
