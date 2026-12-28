# Molecular Viewer

The molecular viewer is an interactive OpenGL application built into the Zinq executable. It displays molecules, plays back trajectories, draws isosurfaces of volumetric data, measures and edits geometries, and sets up and runs electronic structure calculations in the background. It is available in the Windows and x86_64 glibc-based Linux builds.

## Opening Files

The viewer starts with `zinq view`, optionally followed by an `.xyz` or `.cube` file. On Windows, it also opens when the executable is started without arguments, for example by a double click, or when an `.xyz` or `.cube` file is opened with it. Within the viewer, files are opened with `Ctrl+O` or by dropping them onto the window. `Ctrl+C` copies the selected atoms, or the whole molecule without a selection, as XYZ text, and `Ctrl+V` opens XYZ text from the clipboard, including bare atom lines without the atom count and comment, as a new molecule. `Ctrl+W` or 'Close' in the 'File' menu closes the molecule and returns to the start screen.

| Format | Content |
| --- | --- |
| `.xyz` | A single geometry, or a trajectory of consecutive frames with the same atoms |
| `.cube` | A Gaussian cube file with the molecule and one or more volumetric fields, such as orbitals or the electron density |

Trajectories written by the [dynamics targets](running_zinq.md#output-files) and cube files written by the electronic structure targets can be opened directly.

The search box of the start screen, also opened over a loaded molecule with `Ctrl+F` or 'Search PubChem...' in the 'File' menu, looks up compounds in [PubChem](https://pubchem.ncbi.nlm.nih.gov) by name. Name suggestions appear after a short pause in typing, the arrow keys and `Enter` or a click load the 3D structure of a suggestion, `Enter` alone loads the typed name, which also accepts CAS numbers, and `Esc` cancels a running download, clears the box, and then closes the search. The search needs an internet connection, and compounds without a 3D structure in PubChem, such as salts and large biomolecules, cannot be loaded. The 'Surprise Me' button of the start screen, `Ctrl+Shift+F`, or 'Random PubChem Compound' in the 'File' menu loads a randomly drawn compound from the first 200000 PubChem records, which are mostly well-known small molecules with common names, and `Esc` cancels its download.

## Navigation and Display

The left mouse button orbits the camera, `Shift` with the left button or the right button pans it, and the wheel zooms toward the cursor. A double click focuses the camera on an atom, or fits the molecule into the view when it lands on empty space. The orbit follows the trackball or turntable model, toggled with `T`, and `P` switches between perspective and orthographic projection.

The molecule is drawn in one of four styles (Ball and Stick, Space Filling, Wireframe, and Licorice), cycled with `Tab`, with single, inferred multiple, or dashed bonds, cycled with `K`. Bonds are perceived from interatomic distances, and the 'Controls' panel (`F2`) adjusts the bond detection, colors, lighting, fog, background, and labels. Atoms and bonds are ray-cast as exact spheres and cylinders, or drawn as smooth or flat meshes with the 'Geometry' option of the 'Mesh & Quality' section, and lit by a soft key light, whose analytic penumbra shadows they cast on each other and on the orbital surfaces, and by a sky and ground environment, which analytic ambient occlusion darkens at the contacts between atoms. The 'Lighting & Shading' section groups the 'Specular' reflectance and 'Roughness' of the surface material with 'Matte' and 'Glossy' presets under 'Material', the light strengths and the 'Light Offset' of the key light under 'Light', the shadows and ambient occlusion under 'Shadows & Occlusion', and the depth cueing and the dark contour outlines, which are off by default, under 'Effects'.

## Selection and Measurement

The 'Selection' tab shows the formula, the number of atoms and bonds, the molecular mass, and the centroid of the molecule, and a click on an atom inspects it. With `Shift+Click`, two, three, or four atoms are selected, which displays their distance, angle, or dihedral angle. In the edit mode these values can also be typed in exactly, and `M` shows these measurements in the 3D view. `Ctrl+Drag` selects all atoms in a rectangle, `Ctrl+A` selects all atoms, `Ctrl+I` inverts the selection, and `Ctrl+Shift+A` extends it to the whole molecules or fragments bonded to it. 'Select Element' in the 'Edit' menu selects every atom of one element.

## Trajectories

A file with several frames is played back as an animation. `Space` starts and pauses the playback, the arrow keys step through frames and change the speed, and `Home` and `End` jump to the first and last frame. The 'Trajectory' tab shows a slider over all frames, and `Ctrl+Shift+S` saves the trajectory.

## Volumetric Data

For a cube file, `O` toggles the isosurface of the active field, whose positive and negative lobes are drawn in different colors, and `[` and `]` step through the fields of the file. The 'Orbitals' tab sets the isovalue, chosen automatically unless 'Auto Isovalue' is cleared, the opacity, the 'Edge Opacity' that makes translucent lobes more opaque where their surface turns away from the view, the 'Absorption' that tints whatever is seen through a lobe by its color in proportion to the traversed thickness, and, from the charge and spin of the molecule, labels each molecular orbital relative to the frontier orbitals, for example 'MO 4 (HOMO-1)', with buttons that jump to the HOMO and LUMO.

## Building Molecules

The edit mode, entered and left with `E`, turns the viewer into a molecule builder. An element or fragment (phenyl, carboxyl, aldehyde, amide, nitrile, and others) is chosen in the edit panel or in the periodic table, and a click on an atom bonds a new atom to it at a chemically sensible angle, while a click on a hydrogen replaces that hydrogen. Atoms are moved by dragging, a selected distance, angle, or dihedral is changed with `Ctrl+Wheel`, and with two atoms selected the keys `1`, `2`, and `3` set a single, double, or triple bond length.

The 'Add H' button (`Ctrl+H`) fills the open valences with hydrogens, and 'Clean Up' (`Ctrl+L`) relaxes the structure with the [Universal Force Field](../theory/universal_force_field.md), which makes it a reasonable starting point for a quantum chemical optimization. Every change can be undone with `Ctrl+Z` and redone with `Ctrl+Y`, and `Ctrl+S` saves the geometry as an `.xyz` file.

## Calculations

The calculation panel (`F3`) sets up an electronic structure calculation for the displayed molecule. It offers Hartree–Fock and Kohn–Sham DFT, Møller–Plesset perturbation theory, configuration interaction, and CASSCF with the basis set, charge, multiplicity, and method options, together with gradients, geometry optimization, harmonic frequencies, population analyses, and the export of orbitals and the electron density. The panel shows the generated JSON input with the displayed geometry written inline, so it can be edited by hand, copied, or saved as an input file for the command line that needs no separate geometry file. When an edited input runs, the displayed geometry replaces the values of its `system` keys.

`F5` starts the calculation in a background process in the chosen output directory, `Shift+F5` stops it, and `F4` shows its output while it runs. `Ctrl+Shift+L` or 'Optimize Geometry' optimizes the geometry with the chosen method and basis, the electronic structure counterpart of the force field clean-up with `Ctrl+L`. When the calculation finishes, the optimized geometry and the exported orbitals are loaded into the viewer automatically. An input that fails validation is reported with the error message of Zinq.

## Screenshots

`F12` saves a PNG screenshot of the current view, and `Shift+S` opens a dialog to choose the file name. The 'Render' tab sets the 'Screenshot Scale' of up to eight times the window resolution, limited by the largest image the graphics card renders, and a transparent background, for which depth cueing is skipped while the fog matches the background, so that the atoms stay opaque.

## Views as Input Files

'Save View as Input...' in the 'File' menu saves the opened files, the frame, the camera, and all graphics settings as an [input file](running_zinq.md) with the `molecular_view` target, which shows the same view again when it is run. When the `image` of its `write` key is added, the target saves a PNG image without showing a window.

```json
{
    "zinq" : [
        {
            "molecular_view" : {
                "file" : "orbitals.cube",
                "size" : [1280, 720],
                "camera" : {"orientation" : [0.92, 0.38, 0, 0], "projection" : "orthographic"},
                "atoms" : {"style" : "licorice"},
                "background" : {"color" : [1, 1, 1]},
                "orbital" : {"field" : 4, "isovalue" : 0.05},
                "write" : {"image" : "orbital.png", "scale" : 2, "transparent" : false}
            }
        }
    ]
}
```

All keys are optional except for the `file` of a saved image, and the options printed when the target runs, or a saved view, list all available keys with their values. The key `cube` draws a cube file over the molecule from another `file`. The `frame` and the `field` of the cube file are counted from zero. A missing `frame` plays the trajectory, or selects the first frame of an image, a missing `field` selects the HOMO, and a missing or zero `distance` of the camera or `isovalue` is chosen automatically. The `orientation` is a quaternion with the scalar part first, and colors are given by their red, green, and blue channels between 0 and 1. The image has the `size` of the view multiplied by the `scale`, independently of the screen, but individual pixels may differ slightly between graphics cards and drivers, and rarely by a rounding error between runs.

Molecules that were edited, pasted, or downloaded have to be saved as a file and opened before their view is saved. The selection is not part of the saved view, and the atom labels and measurements are drawn only in the window and not in images. Images also need a graphical session, which a virtual display such as `xvfb-run` provides on a server.

## Shortcuts

`F1` shows the complete list of keyboard and mouse shortcuts, of which the most common are listed below. The 'Help' menu also opens this documentation and shows the version of Zinq.

| Key | Action |
| --- | --- |
| `R`, `F` | Reset the camera, fit the molecule in the view |
| `1`, `2`, `3` | View along the XY, XZ, and YZ planes |
| `Tab`, `Shift+Tab` | Next and previous view style |
| `B`, `L`, `H` | Dark or light background, atom labels, viewport HUD |
| `E`, `Esc` | Toggle the edit mode, cancel or deselect |
| `Del`, `Shift+Del` | Delete the selected atoms with or without their hydrogens |
| `Space`, `Left`, `Right` | Play or pause, previous and next frame |
| `F1`, `F2`, `F3`, `F4`, `F5` | Help, controls, calculation setup, calculation output, run |
| `F11`, `F12` | Fullscreen, quick screenshot |
| `Ctrl+O`, `Ctrl+W`, `Ctrl+S`, `Ctrl+Q` | Open, close, save geometry, quit |
| `Ctrl+C`, `Ctrl+V` | Copy the selection or molecule as XYZ, paste XYZ as a new molecule |
| `Ctrl+F`, `Ctrl+Shift+F` | Search PubChem, load a random PubChem compound |
