# Line Plots

The `plot` subcommand shows the columns of [matrix files](matrix_tools.md#file-format) as lines in a window that contains nothing but the plot.

```bash
zinq plot A.mat
zinq plot A.mat:0,2 B.mat:1
zinq plot CROSS.mat:1,2 --ylog --xlabel "Collision Energy (Eₕ)" --ylabel "Cross Section (a₀²)" -l "³Π→¹Δ,³Π→¹Σ⁺"
```

The first column of a file is the $x$ axis. The comma-separated numbers after the colon select the remaining columns, counted from zero. Without a selection, all columns are plotted. Only the first eight lines are visible at first, and a click in the legend shows the others. A file with a single column is plotted over its row index. Complex matrices written by zinq with a grid, such as wavefunctions, hold the real and imaginary parts in neighboring columns.

| Option | Meaning |
| --- | --- |
| `-a`, `--animate` | Comma-separated numbers of columns per animation frame, one for every file, 0 for still lines by default |
| `--alphas` | Opacities of the lines between 0 and 1, 1 by default |
| `--colors` | Colors of the lines, the first 8 named ones in turn by default |
| `--dpi` | Resolution of the saved plot in dots per inch, 600 by default |
| `--fps` | Frames per second of the animation, 60 by default, allowed only if a plot has the option `-a` |
| `--layout` | Numbers of rows and columns of [several plots](#several-plots), e.g. `--layout 2,2`, one row by default |
| `-l`, `--legends` | Comma-separated labels of the lines in the order of their selection, the file name and the column by default |
| `-o`, `--output` | Path of a `.png` file to which the plot is saved instead of showing the window |
| `-t`, `--title` | Title of the plot |
| `--markers` | Markers at the points of the lines, `none` by default |
| `--offsets` | Comma-separated numbers added to the lines after scaling, 0 by default |
| `--scales` | Comma-separated factors multiplying the lines, 1 by default |
| `--size` | Width and height of the saved image in centimeters, `8.5,6.4` for every plot by default |
| `--styles` | Styles of the lines, `solid` by default |
| `--theme` | Background of the saved plot, `light` for print by default or `dark` as in the window |
| `--widths` | Widths of the lines in pixels, 2 by default |
| `--xlabel` | Label of the $x$ axis |
| `--ylabel` | Label of the $y$ axis |
| `--xlim` | Limits of the $x$ axis, e.g. `--xlim 0.8,3.5`, fitted to the data by default |
| `--ylim` | Limits of the $y$ axis, e.g. `--ylim -1,2`, fitted to the data with a margin of 5 % at the top and bottom by default |
| `--xlog` | Logarithmic $x$ axis |
| `--ylog` | Logarithmic $y$ axis |

A color is one of `blue`, `orange`, `teal`, `yellow`, `pink`, `green`, `violet`, `red`, `gray`, `cyan`, `magenta`, `lime`, `gold`, `brown`, `olive`, `navy`, `maroon`, and `black`, or six hexadecimal digits such as `ff8800`. The named colors are slightly darker in plots saved with a white background, while hexadecimal colors are used as they are. The color `black`, also called `white`, always contrasts with the background.

A marker is one of `circle`, `square`, `diamond`, `up`, `down`, `left`, `right`, `cross`, `plus`, `asterisk`, and `none`, where the directions are triangles. Markers suit lines with few points. On lines with many points, they merge into a thick line.

A style is one of `solid`, `dashed`, `dotted`, and `dashdot`. Styles keep the lines distinguishable without colors. The legend shows a sample of every line with its marker.

The elements of lists are separated by commas or spaces, so `--offsets -1,1` and `--offsets -1 1` are equivalent. If a file name is only a number, a color, a marker, or a style, it could be mistaken for an element of the preceding list, so it must be given with a path, e.g. `./1`. The legends are separated only by commas and must be quoted in PowerShell, e.g. `-l "A,B"`.

The values of the legends, offsets, scales, and styles are assigned to the lines in the order of their selection. For example, `zinq plot U.mat:0 WFN.mat:0 --scales 1,0.1 --offsets 0,2` draws a potential and a wavefunction, which is reduced to a tenth and raised by 2.

Lines without a value keep the default. To skip a line, leave its legend, color, marker, or style empty, so `-l ",B"` names only the second line. A number cannot be left empty, so give its default instead, e.g. a scale of 1.

## Animation

The option `-a` animates a file that holds a sequence of steps in its columns. In every frame, the plotted columns move forward by the given number. For example, the wavefunction of two states occupies four columns per step, the real and imaginary parts of both states, and is animated by

```bash
zinq plot WFN.mat -a 4
zinq plot WFN.mat:0,1 U.mat:0 -a 4 --scales 1,1,10 --fps 120
```

The first command shows all four columns. The second one shows the first state over a potential, which stays still because it has no number of columns per frame.

The animation starts at once and repeats. The `Pause` button or the space bar stops it, the slider selects a frame, and the arrow keys step by one frame. The $y$ axis is fitted to all frames, so it does not move during the animation.

## Several Plots

An argument `+` starts another plot in the same window, which has its own files and options, for example

```bash
zinq plot WFN.mat:0,1 -a 4 + POP.mat --xlabel "Time (a.u.)" --ylabel "Population"
zinq plot A.mat + B.mat + C.mat + D.mat --layout 2,2 -o figure.png
```

The first command shows an animated wavefunction next to the populations. The second one saves four plots in two rows and two columns. The plots fill the grid row by row, and without the option `--layout` all of them are in one row.

The options `--dpi`, `--fps`, `--layout`, `-o`, `--size`, and `--theme` hold for all plots. They are given only once, after any plot. All other options belong only to the plot between two `+` arguments.

All animations are played together and controlled by the same slider. Those with fewer frames stay at their last one. Drag the edges between the plots with the left mouse button to resize them.

## Saving Images

The option `-o` saves the plot to a PNG image without showing the window, for example

```bash
zinq plot POP.mat -o population.png --xlabel "Time (a.u.)" --ylabel "Population" -l "State 1,State 2"
zinq plot POP.mat -o population.png --size 17,8 --dpi 300
```

The image is drawn for print, with black axes on a white background. The default size of 8.5 × 6.4 cm fits a column of a typical journal. With several plots, the image grows by this size for every row and column. The file also stores the resolution, so other programs insert the image in the right size.

The text is 8 points high, and a line width of 1 pixel in the window corresponds to 0.53 points on paper. Neither depends on the size or the resolution. An animation is saved at its first frame, or at the `frame` given in an [input file](#json-input).

In the window, press `Ctrl+S` to save the plot as it is shown, with the same limits, visible lines, plot sizes, frame of the animation, and settings changed in the menu, such as the position of the legend. The options `--size`, `--dpi`, and `--theme` also apply to images saved from the window.

The option `-o` overwrites an existing file without a question, while the window asks first. Saving needs a graphical session even without the window, so it does not work on a computer without a display.

## Exporting the Input

The `Ctrl+E` shortcut in the window exports the plots as they are shown to an [input file](#json-input), so that a figure adjusted by hand is reproduced by `zinq plot.json` or edited further. The input holds the layout, titles, labels, current limits, logarithmic scales, and the visible lines with their names and appearance, while the size, resolution, and theme of the image and the frame rate are taken from the original options. A paused animation is exported with its current `frame`, at which the input opens it again, while a running one is exported without it and plays from the start. Lines hidden in the legend are left out unless all lines of a plot are hidden. The position of the legend, the inverted axes, the resized plots, and the other settings of the menu have no counterpart in the input, so they are not exported. The paths of the matrix files are written as they were given, so relative ones require running zinq from the same directory. To save an image instead of showing the window, add the key `image` to `write`.

## Opening Files

A file dropped on the window or selected by the `Ctrl+O` shortcut is opened without losing the changes made in the window. A matrix file adds all its columns as still lines to the plot under the cursor, whose axes are fitted again, while a `.json` [input file](#json-input) replaces all plots by those of its first `line_plot` target. The command `zinq plot` without files opens an empty window with a button that selects a file, and `zinq plot +` one with two empty plots.

## Editing Lines and Plots

The menu of a plot, opened by a right click, adds an empty plot to the window or removes the plot. The submenu of a line in the `Legend` submenu removes the line or moves it to another plot or a new one, and the plots are numbered by rows. The grid is extended or reduced to fit the number of plots, and the size of the saved image follows it unless it was given by the option `--size`. The files on the disk are never changed.

The `Ctrl+Z` shortcut undoes all changes made since a menu was opened, or the last opened file, and further presses undo the earlier ones. The limits of the axes and the visibility of the lines also return to their state before the undone change, but zooming and clicks in the legend are not undone separately.

## Labels and Navigation

Labels are plain Unicode text and are not typeset by LaTeX. Large and small numbers at the ticks are written with powers of ten. A logarithmic axis without limits needs at least one positive value, otherwise the plot is rejected.

Dragging with the left mouse button moves the plot, the wheel zooms at the cursor, dragging with the right button zooms into a rectangle, and a double click fits the axes to the visible lines. The same actions over an axis affect only that axis. A click on a line in the legend hides or shows it, and a right click opens a menu with further settings. The title is edited at the top of the menu, and the label, limits, logarithmic scale, and appearance of an axis in its submenu, which also opens by a right click on the axis. The `Legend` submenu, also opened by a right click on the legend, moves or hides the legend and has a submenu for every line with its name, style, marker, width, opacity, and color, where a selected color is used as it is on both backgrounds. An empty title or label of an axis is not shown, while an empty name of a line returns to the original one. These changes also appear in images saved from the window, but they are lost when it is closed unless they are [exported](#exporting-the-input). The position of the cursor is shown in the corner of the plot. The command returns when the window is closed.

## JSON Input

The `line_plot` target shows the same plots from an [input file](../guide/running_zinq.md), e.g. after a calculation that writes the plotted files.

```json
{
    "zinq" : [
        {
            "line_plot" : {
                "plots" : [
                    {
                        "files" : ["WFN.mat"],
                        "columns" : [[0, 1]],
                        "animate" : [4]
                    },
                    {
                        "files" : ["POP.mat", "CROSS.mat"],
                        "columns" : [[0, 1], [2]],
                        "legends" : ["State 1", "State 2", "Cross Section"],
                        "offsets" : [0, 0, 0.5],
                        "scales" : [1, 1, 0.1],
                        "title" : "Results",
                        "x" : {"label" : "Time (a.u.)", "limits" : [0, 3000]},
                        "y" : {"label" : "Population", "logarithmic" : false}
                    }
                ],
                "layout" : [1, 2],
                "fps" : 60
            }
        }
    ]
}
```

Only `plots` with the `files` of every plot are required. A single plot is also given in the array, and an empty array of files starts an empty plot. The key `columns` holds one array of column numbers per file, and `null` in place of an array selects all columns of that file. If `columns` is empty or missing, all columns of all files are selected.

The keys `alphas`, `colors`, `markers`, `styles`, and `widths` are arrays like `scales`. The value `null` in any of these arrays keeps the default of that line, e.g. `"scales" : [null, 0.1]`. The key `animate` holds the number of columns per frame of every file.

The keys `layout`, `fps`, `frame`, and `write` hold for all plots. The key `frame`, counted from zero, pauses the animation at that frame and selects the frame of a saved image. Files with fewer frames stay at their last one.

The key `write` describes the saved image, e.g. `"write" : {"image" : "plot.png", "size" : [8.5, 6.4], "dpi" : 600, "theme" : "light"}`. If the `image` is missing, the window is shown instead, and the next targets of the input wait until it is closed.

## Availability

The plot is available in the same builds as the [viewer](viewer.md). Other builds print `PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN` or a message that the plot could not be saved.
