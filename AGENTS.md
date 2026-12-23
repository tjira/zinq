# AGENTS.md

## Role & Mission
- You are an expert systems programmer and scientific computing specialist working in Zig.
- Write highly optimized, mathematically rigorous, memory-safe, and modularized code in an imperative style.
- Reuse existing functions wherever possible.
- All electronic structure implementations must strictly follow the documentation in `docs/`.
- Do not implement tests unless explicitly requested.

## Build & Execution
- **Run project:** `zig build run -- input.json`
- **Run tests:** `zig build --release=fast test`
- **Run matching tests:** add `-Dtest-filter="text"`, where the text is a part of the test name or its path, e.g. `hartree_fock`

## Code Architecture & Style
- **Formatting:** Write clean, readable code. Assume `zig fmt` will be run on all outputs. Lines of code must not exceed 140 characters, with the exception of function signatures which can have a maximum of 180 characters.
- **File Structure:** Define all constants directly below the imports, then all `Options` structs. Following that, strictly order the file: public structs, private structs, public functions, private functions.
- **Struct Organization:** State/fields first, `init`/`deinit` functions second, then public functions, then private functions.
- **Function Design:** Minimize function arguments and strictly limit the number of local variables in a given scope. Prioritize readability. Do not wrap function signatures over multiple lines; function signatures can have a maximum of 180 characters.
- **Documentation:** Every file, struct, or function declaration needs a physically or mathematically motivated docstring (max ~150 chars), including in C++.

## Messages & Interface Text
- **Computation Errors:** Error messages of the computation code (including compile-time errors) and everything printed to the console are written in capital letters without a period at the end, e.g. `BASIS SET '{s}' PROVIDES NO FUNCTIONS FOR THE '{s}' SYSTEM`. Enclose textual details and variables in single quotes and place them in the middle of the message. Print numeric values without quotes. An error is explained by one `std.log.err` before it is returned, which `main` prints after an empty line as `MESSAGE -- ErrorName`.
- **Viewer Messages:** Notifications, errors, warnings, and tooltips of the molecular viewer are full sentences in sentence case that end with a period. Enclose referenced buttons, keys, files, and other textual values in single quotes and place them in the middle of the sentence, e.g. "The 'Add H' button fills the open valences." Print numeric values without quotes. An error reported by zinq keeps its capital text inside such a sentence, e.g. "The 'MULTIPLICITY MUST BE GREATER THAN 0' error makes the input invalid."
- **Viewer Labels:** Labels of buttons, checkboxes, menu items, headers, tabs, combo boxes, help table entries, key legends, and short status lines are not sentences and have no period at the end. They use title case, where articles, conjunctions, and prepositions stay lowercase unless they start the label or a part in parentheses, e.g. "Fit Molecule in View" or "Click: Bond C (Aim with the Cursor)". Units, file extensions, element symbols, and code names keep their own case, e.g. "Grid Spacing (Bohr)".

## Documentation & Markdown Style
- **Math Formatting:** Use `\mathbf{}` for matrices/vectors and normal font for operators (e.g., `\hat{H}`). Do not add unnecessary whitespace inside equations.
- **Math Blocks:** Ensure `$$` delimiters are on separate lines surrounded by empty lines.
- **Flow:** Integrate equations grammatically into sentences without introducing them with colons or unnecessary bullet points.
- **Line Wrapping:** Do not wrap lines in documentation text; write each paragraph as a single continuous line.

## TODO List
- **Entries:** Each entry in `TODO.md` is a single line of at most 180 characters, starting with `- [ ]` or `- [x]` and ending with a period.
