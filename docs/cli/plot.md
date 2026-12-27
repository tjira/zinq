# Line Plots

The `plot` subcommand shows the columns of [matrix files](matrix_tools.md#file-format) as lines in a window that contains nothing but the plot.

```bash
zinq plot A.mat
zinq plot A.mat:0,2 B.mat:1
zinq plot CROSS.mat:1,2 --ylog --xlabel "Collision Energy (Eₕ)" --ylabel "Cross Section (a₀²)" -l "³Π→¹Δ,³Π→¹Σ⁺"
```

The first column of a file is the $x$ axis, and the comma-separated numbers after the colon select the remaining columns, counted from zero. Without a selection, all columns are plotted, but only the first eight lines are visible at first, and the others are enabled by a click in the legend. A file with a single column is plotted over its row index. Complex matrices written by zinq with a grid, such as wavefunctions, hold the real and imaginary parts in neighboring columns.

| Option | Meaning |
| --- | --- |
| `-l`, `--legends` | Comma-separated labels of the lines in the order of their selection, the file name and the column by default |
| `-t`, `--title` | Title of the plot |
| `--offsets` | Comma-separated numbers added to the lines after scaling, 0 by default |
| `--scales` | Comma-separated factors multiplying the lines, 1 by default |
| `--xlabel` | Label of the $x$ axis |
| `--ylabel` | Label of the $y$ axis |
| `--xlim` | Limits of the $x$ axis, e.g. `--xlim 0.8,3.5`, fitted to the data by default |
| `--ylim` | Limits of the $y$ axis, e.g. `--ylim -1,2`, fitted to the data with a margin of 5 % at the top and bottom by default |
| `--xlog` | Logarithmic $x$ axis |
| `--ylog` | Logarithmic $y$ axis |

The legends, offsets, and scales belong to the lines in the order of their selection, and lines without a value keep the default. For example, `zinq plot U.mat:0 WFN.mat:0 --scales 1,0.1 --offsets 0,2` draws a wavefunction reduced to a tenth and raised by 2 over its potential.

Labels are plain Unicode text and are not typeset by LaTeX. In PowerShell, a selection of more columns must be quoted, e.g. `"A.mat:0,2"`, and so must the limits, e.g. `"0.8,3.5"`.

Dragging with the left mouse button moves the plot, the wheel zooms at the cursor, dragging with the right button zooms into a rectangle, and a double click fits the axes to the visible lines. The same actions over an axis affect only that axis. A click on a line in the legend hides or shows it, and a right click opens a menu with further settings. The position of the cursor is shown in the corner of the plot. The command returns when the window is closed.

## JSON Input

The `line_plot` target shows the same plot from an [input file](../guide/running_zinq.md), e.g. after a calculation that writes the plotted files.

```json
{
    "zinq" : [
        {
            "line_plot" : {
                "files" : ["POP.mat", "CROSS.mat"],
                "columns" : [[0, 1], [2]],
                "legends" : ["State 1", "State 2", "Cross Section"],
                "offsets" : [0, 0, 0.5],
                "scales" : [1, 1, 0.1],
                "title" : "Results",
                "x" : {"label" : "Time (a.u.)", "limits" : [0, 3000]},
                "y" : {"label" : "Population", "logarithmic" : false}
            }
        }
    ]
}
```

Only `files` is required. The key `columns` holds one array of column numbers per file, where `null` in place of an array selects all columns of that file. The targets that follow in the input wait until the window is closed.

## Availability

The plot is available in the same builds as the [viewer](viewer.md), and the others print `PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN`.
