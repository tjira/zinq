# Wavepacket Dynamics and Spectra

This example solves the time-dependent Schrödinger equation for nuclear wavepackets on a grid with the [split-operator method](../../theory/quantum_dynamics/split_operator_method.md). It computes vibrational eigenstates by imaginary-time propagation, a spectrum from the autocorrelation function, and the exact nonadiabatic dynamics on a model with two electronic states.

## Vibrational Eigenstates

The input `quantum_dynamics_morse_imag.json` relaxes a Gaussian wavepacket in the Morse potential $V(x)=D(1-e^{-a(x-r_0)})^2$, with the default parameters $D=0.2$, $a=1$, and $r_0=0$ and a mass of 2000, to its two lowest eigenstates.

```json
{
    "zinq" : [
        {
            "quantum_dynamics" : {
                "grid" : {
                    "bounds" : [[-2, 8]],
                    "npoint" : 256
                },
                "initial_conditions" : {
                    "position" : [0.5],
                    "momentum" : [0],
                    "gamma" : [20],
                    "state" : 0
                },
                "potential" : {
                    "morse" : {}
                },
                "imaginary" : {
                    "nstate" : 2
                },
                "mass" : [2000],
                "iterations" : 1000,
                "time_step" : 1,
                "log_interval" : 200
            }
        }
    ]
}
```

Each state is propagated for `iterations` steps in imaginary time, during which the energy decreases monotonically, and the converged state is checked by the residual $\|(\hat{H}-\langle\hat{H}\rangle)\psi\|$.

```
IMAGINARY-TIME STATE 0 CONVERGED WITH 3.17e-7 Eh HAMILTONIAN RESIDUAL
IMAGINARY-TIME STATE 1 CONVERGED WITH 5.46e-7 Eh HAMILTONIAN RESIDUAL

FINAL ENERGY OF VIBRONIC STATE 00:    0.00700857 Eh
FINAL ENERGY OF VIBRONIC STATE 01:    0.02065070 Eh
```

The Morse oscillator has the exact eigenvalues $E_n=\omega(n+\frac{1}{2})-\frac{\omega^2}{4D}(n+\frac{1}{2})^2$ with $\omega=a\sqrt{2D/m}$, which gives $E_0=0.0070086$ $E_h$ and $E_1=0.0206507$ $E_h$, in agreement with all printed digits. The eigenstates of one-, two-, and three-dimensional harmonic oscillators are computed in the same way by the inputs `quantum_dynamics_ho-1d_imag.json` to `quantum_dynamics_ho-3d_imag.json`.

## Spectrum from the Autocorrelation Function

A displaced wavepacket in a harmonic potential oscillates, and its autocorrelation function $C(t)=\langle\psi(0)|\psi(t)\rangle$ contains the frequencies of all eigenstates it overlaps with. The input `quantum_dynamics_ho-2d_real.json` propagates a packet displaced to $(1,1)$ in the isotropic two-dimensional oscillator with unit force constants and masses.

```json
"potential" : {
    "harmonic" : {
        "k" : [1, 1]
    }
},
"spectrum" : {
    "padding" : 100000,
    "write" : {
        "spectrum" : "SPECTRUM.mat"
    }
},
"write" : {
    "acf" : "ACF.mat"
}
```

The autocorrelation function is multiplied by a Gaussian window that decays to `threshold` at the final time, padded with zeros to refine the energy grid, and Fourier transformed. The file `SPECTRUM.mat`, which is plotted by [`zinq plot SPECTRUM.mat`](../../cli/plot.md), holds the energy in the first column and the intensity in the second, and its peaks lie at the eigenvalues $E=n_x+n_y+1$ of the oscillator, from $E=1$ upward. The intensity of each peak is the summed population of the degenerate eigenstates at that energy in the initial packet.

## Nonadiabatic Wavepacket Dynamics

The input `quantum_dynamics_tully-1_real.json` gives the exact solution of the [Tully model](nonadiabatic_model_dynamics.md) used for the trajectory methods. A Gaussian with $\gamma=2$ starts at $x=-10$ with momentum 15 on the lower adiabatic state, `"adiabatic" : true` in `initial_conditions`, and the populations are reported in the adiabatic representation, `"adiabatic" : true` in the target.

```json
"grid" : {
    "bounds" : [[-24, 32]],
    "npoint" : 2048
},
"initial_conditions" : {
    "position" : [-10],
    "momentum" : [15],
    "gamma" : [2],
    "state" : 0,
    "adiabatic" : true
},
"potential" : {
    "tully_1" : {}
}
```

The grid must contain the whole packet for the full propagation time, and its spacing must resolve the largest momentum, $|k|<\pi/\Delta x$, which is about 115 here. After 3000 steps the packet has passed the crossing and split into the two states, with the final populations 0.677 and 0.323. The file `POP_QD.mat` holds the populations at every step, which are plotted by `zinq plot POP_QD.mat`, which is the reference for the populations of the trajectory methods.

## Other Models

The repository contains inputs for the Hénon–Heiles potential, the $E\otimes e$ Jahn–Teller model with a conical intersection, a time-dependent linear crossing, and the three Tully models. Inputs ending in `_real` propagate in real time, those ending in `_imag` relax eigenstates, and those ending in `_cross` compute [scattering cross sections](scattering_cross_sections.md). Wavefunctions are written with `"write" : {"wavefunction" : "psi.mat"}` and the potentials themselves with the `potential_plot` target.
