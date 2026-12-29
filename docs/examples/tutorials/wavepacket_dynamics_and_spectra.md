# Wavepacket Dynamics and Spectra

This example solves the time-dependent Schrödinger equation for nuclear wavepackets on a grid with the [split-operator method](../../theory/quantum_dynamics/split_operator_method.md). It first computes vibrational eigenstates by propagation in imaginary time. It then obtains a spectrum from the autocorrelation function. The last part solves a model with two electronic states exactly.

## Vibrational Eigenstates

The input `quantum_dynamics_morse_imag.json` relaxes a Gaussian wavepacket to the two lowest eigenstates of the Morse potential $V(x)=D(1-e^{-a(x-r_0)})^2$. The potential has the default parameters $D=0.2$, $a=1$, and $r_0=0$, and the mass is 2000.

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

Each state is propagated for `iterations` steps in imaginary time, during which the energy only decreases. The residual $\|(\hat{H}-\langle\hat{H}\rangle)\psi\|$ shows how well the state has converged. It is zero for an exact eigenstate.

```
IMAGINARY-TIME STATE 0 CONVERGED WITH 3.17e-7 Eh HAMILTONIAN RESIDUAL
IMAGINARY-TIME STATE 1 CONVERGED WITH 5.46e-7 Eh HAMILTONIAN RESIDUAL

FINAL ENERGY OF VIBRONIC STATE 00:    0.00700857 Eh
FINAL ENERGY OF VIBRONIC STATE 01:    0.02065070 Eh
```

The Morse oscillator has the exact eigenvalues $E_n=\omega(n+\frac{1}{2})-\frac{\omega^2}{4D}(n+\frac{1}{2})^2$ with $\omega=a\sqrt{2D/m}$. These are $E_0=0.0070086$ $E_h$ and $E_1=0.0206507$ $E_h$, in agreement with all printed digits. The eigenstates of one-, two-, and three-dimensional harmonic oscillators are computed in the same way by the inputs `quantum_dynamics_ho-1d_imag.json` to `quantum_dynamics_ho-3d_imag.json`.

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

The autocorrelation function is multiplied by a Gaussian window that decays to `threshold` at the final time. It is then padded with zeros, which refines the energy grid, and Fourier transformed. The file `SPECTRUM.mat` holds the energy in the first column and the intensity in the second. It is plotted by [`zinq plot SPECTRUM.mat`](../../cli/plot.md).

The peaks lie at the eigenvalues $E=n_x+n_y+1$ of the oscillator, from $E=1$ upward. Several eigenstates can have the same energy. The intensity of a peak is their total population in the initial packet.

## Nonadiabatic Wavepacket Dynamics

The input `quantum_dynamics_tully-1_real.json` gives the exact solution of the [Tully model](nonadiabatic_model_dynamics.md) used for the trajectory methods. A Gaussian with $\gamma=2$ starts at $x=-10$ with momentum 15 on the lower state. The key `"adiabatic" : true` appears twice. In `initial_conditions`, it selects the adiabatic state as the initial one. In the target, it reports the populations of the adiabatic states.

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

The grid must contain the whole packet for the full propagation time. Its spacing must also resolve the largest momentum, which has to stay below $\pi/\Delta x$, about 115 here. After 3000 steps, the packet has passed the crossing and split into the two states, with the final populations 0.677 and 0.323. The file `POP_QD.mat` holds the populations at every step and is plotted by `zinq plot POP_QD.mat`. It is the reference for the trajectory methods.

## Other Models

The repository contains inputs for the Hénon–Heiles potential, the $E\otimes e$ Jahn–Teller model with a conical intersection, a time-dependent linear crossing, and the three Tully models. Inputs ending in `_real` propagate in real time, those ending in `_imag` relax eigenstates, and those ending in `_cross` compute [scattering cross sections](scattering_cross_sections.md). Wavefunctions are written with `"write" : {"wavefunction" : "psi.mat"}` and the potentials themselves with the `potential_plot` target.
