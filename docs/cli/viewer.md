# Viewer

The `view` subcommand opens the [molecular viewer](../guide/molecular_viewer.md) in its own window.

```bash
zinq view
zinq view trajectory.xyz
zinq view orbitals.cube
```

The optional argument is a molecule or trajectory in the `.xyz` format, or a Gaussian `.cube` file with volumetric data. Without an argument, the viewer starts empty, ready to open a file or build a molecule in the edit mode. The command returns when the window is closed.

On Windows, the viewer also starts when the executable is launched without arguments from the file explorer. It can be associated with `.xyz` and `.cube` files, so that a double click opens them.

The viewer is not part of the macOS builds, the Linux builds for aarch64, and the static musl Linux builds. There, `zinq view` prints `VIEWER IS NOT AVAILABLE OR FAILED TO OPEN`.
