# Molecular Viewer

The molecular viewer is an interactive OpenGL application built into the Zinq executable. It displays, measures, and edits molecules, plays back trajectories, and draws isosurfaces of volumetric data. It can also set up electronic structure calculations and run them in the background. It is available in the Windows and x86_64 glibc-based Linux builds.

## Opening Files

The viewer starts with `zinq view`, optionally followed by an `.xyz` or `.cube` file. On Windows, it also opens when the executable is started by a double click, or when an `.xyz` or `.cube` file is opened with it. Within the viewer, open files with `Ctrl+O` or drop them onto the window. `Ctrl+W` or 'Close' in the 'File' menu closes the molecule and returns to the start screen.

`Ctrl+C` copies the selected atoms as XYZ text, or the whole molecule if nothing is selected. `Ctrl+V` opens XYZ text from the clipboard as a new molecule. The text may also contain only the atom lines, without the atom count and the comment.

| Format | Content |
| --- | --- |
| `.xyz` | A single geometry, or a trajectory of consecutive frames with the same atoms |
| `.cube` | A Gaussian cube file with the molecule and one or more volumetric fields, such as orbitals or the electron density |

Trajectories written by the [dynamics targets](running_zinq.md#output-files) and cube files written by the electronic structure targets can be opened directly.

Compounds can be loaded by name from [PubChem](https://pubchem.ncbi.nlm.nih.gov), which needs an internet connection. The search box is on the start screen. Over a loaded molecule, it opens with `Ctrl+F` or 'Search PubChem...' in the 'File' menu. Suggestions appear after a short pause in typing and are chosen with the arrow keys and `Enter` or with a click. `Enter` alone loads the typed name, which can also be a CAS number. `Esc` cancels a running download, clears the box, and then closes the search. Compounds without a 3D structure in PubChem, such as salts and large biomolecules, cannot be loaded.

The 'Surprise Me' button of the start screen loads a random compound. `Ctrl+Shift+F` and 'Random PubChem Compound' in the 'File' menu do the same. The compound is drawn from the first 200000 PubChem records, which are mostly well-known small molecules with common names. `Esc` cancels the download.

## Navigation and Display

Drag with the left mouse button to rotate the view. Drag with the right button, or with `Shift` and the left button, to move it. The wheel zooms toward the cursor. A double click on an atom centers the view on it, and a double click on empty space fits the whole molecule into the view. The orbit follows the trackball or turntable model, toggled with `T`, and `P` switches between perspective and orthographic projection.

The molecule is drawn in one of four styles, Ball and Stick, Space Filling, Wireframe, or Licorice, which `Tab` cycles through. `K` switches between single, multiple, and dashed bonds. Bonds are detected from the distances between the atoms. The 'Controls' panel (`F2`) adjusts the bond detection, colors, lighting, fog, background, and labels.

Atoms and bonds are drawn as exact spheres and cylinders by default. The 'Geometry' option of the 'Mesh & Quality' section switches to smooth or flat meshes. The scene is lit by one main light, called the key light, and by soft light from the surroundings. The key light casts shadows on the atoms and orbitals, and the places where atoms touch are darkened.

The 'Lighting & Shading' section has four groups. 'Material' sets the 'Specular' reflectance and the 'Roughness' of the surface and has the presets 'Matte' and 'Glossy'. 'Light' sets the light strengths and the 'Light Offset' of the key light. 'Shadows & Occlusion' controls the shadows and the darkening between atoms, and 'Effects' controls the depth cueing and the dark outlines, which are off by default.

## Selection and Measurement

The 'Selection' tab shows the formula, the number of atoms and bonds, the molecular mass, and the centroid of the molecule. A click on an atom shows its details. Select two, three, or four atoms with `Shift+Click` to see their distance, angle, or dihedral angle. In the edit mode, these values can also be typed in exactly. `M` shows the measurements in the 3D view.

`Ctrl+Drag` selects all atoms in a rectangle, `Ctrl+A` selects all atoms, `Ctrl+I` inverts the selection, and `Ctrl+Shift+A` extends it to the whole molecules or fragments bonded to it. 'Select Element' in the 'Edit' menu selects every atom of one element.

## Trajectories

A file with several frames is played back as an animation. `Space` starts and pauses the playback, the arrow keys step through frames and change the speed, and `Home` and `End` jump to the first and last frame. The 'Trajectory' tab shows a slider over all frames, and `Ctrl+Shift+S` saves the trajectory.

## Volumetric Data

For a cube file, `O` shows or hides the isosurface of the active field. Its positive and negative lobes have different colors. `[` and `]` step through the fields of the file. The isosurface is hidden while the atoms differ from those of the cube file and returns when the edit is undone.

The 'Orbitals' tab sets the appearance of the isosurface. The isovalue is chosen automatically unless 'Auto Isovalue' is cleared. Besides the opacity, 'Edge Opacity' makes translucent lobes more opaque where their surface turns away from the view. 'Absorption' tints whatever is seen through a lobe, and a thicker lobe tints it more.

The tab also labels each molecular orbital relative to the frontier orbitals, for example 'MO 4 (HOMO-1)'. The labels follow from the charge and spin of the molecule, and two buttons jump to the HOMO and the LUMO.

## Building Molecules

The edit mode turns the viewer into a molecule builder. `E` enters and leaves it. Choose an element or a fragment, such as phenyl, carboxyl, aldehyde, amide, or nitrile, in the edit panel or in the periodic table. A click on an atom then bonds the new atom to it at a chemically sensible angle, and a click on a hydrogen replaces it.

Atoms are moved by dragging. `Ctrl+Wheel` changes a selected distance, angle, or dihedral. With two atoms selected, the keys `1`, `2`, and `3` set the length of a single, double, or triple bond.

The 'Add H' button (`Ctrl+H`) fills the open valences with hydrogens. 'Clean Up' (`Ctrl+L`) relaxes the structure with the [Universal Force Field](../theory/universal_force_field.md), which gives a reasonable starting point for a quantum chemical optimization. `Ctrl+Z` undoes and `Ctrl+Y` redoes every change, and `Ctrl+S` saves the geometry as an `.xyz` file.

## Calculations

The calculation panel (`F3`) sets up an electronic structure calculation for the displayed molecule. It offers Hartree–Fock, Kohn–Sham DFT, Møller–Plesset perturbation theory, configuration interaction, and CASSCF. The basis set, charge, multiplicity, and method options are set there as well. The panel can also request gradients, geometry optimization, harmonic frequencies, population analyses, and the export of orbitals and the electron density.

The panel shows the generated JSON input, which can be edited by hand, copied, or saved. It contains the displayed geometry, so the saved file runs on the command line without a separate geometry file. When an edited input runs, the displayed geometry replaces the values of its `system` keys.

`F5` starts the calculation in the background in the chosen output directory, `Shift+F5` stops it, and `F4` shows its output while it runs. When it finishes, the optimized geometry and the exported orbitals are loaded automatically. If the input is not valid, the viewer shows the error message of Zinq.

`Ctrl+Shift+L` or 'Optimize Geometry' optimizes the geometry with the method and basis chosen in the panel. This is more accurate but slower than the force field clean-up with `Ctrl+L`. It uses the options of the panel, so it is not available while the input is edited by hand.

## Screenshots

`F12` saves a PNG screenshot of the current view, and `Shift+S` opens a dialog to choose the file name. In the 'Render' tab, 'Screenshot Scale' enlarges the image up to eight times the window resolution, as far as the graphics card allows. The background can also be made transparent. Depth cueing is then skipped if the fog has the color of the background, so the atoms stay opaque.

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

`F1` shows all keyboard and mouse shortcuts. The most common ones are listed below. The 'Help' menu also opens this documentation and shows the version of Zinq.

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
