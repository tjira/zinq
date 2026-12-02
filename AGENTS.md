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

## Code Architecture & Style
- **Formatting:** Write clean, readable code. Assume `zig fmt` will be run on all outputs. Lines of code must not exceed 140 characters, with the exception of function signatures which can have a maximum of 180 characters.
- **File Structure:** Define all `Options` structs at the very top. Following that, strictly order the file: public structs, private structs, public functions, private functions.
- **Struct Organization:** State/fields first, `init`/`deinit` functions second, then public functions, then private functions.
- **Function Design:** Minimize function arguments and strictly limit the number of local variables in a given scope. Prioritize readability. Do not wrap function signatures over multiple lines; function signatures can have a maximum of 180 characters.
- **Documentation:** Every file, struct, or function declaration needs a physically or mathematically motivated docstring (max ~150 chars), including in C++.
- **Error Handling:** All error messages of the computation code and all console output (including compile-time errors) must be written in capital letters without a period at the end. Any error details or variables printed with the message must be enclosed in single quotes somewhere in the middle of the message, not at the end.
- **Viewer Text:** Notifications, errors, warnings, and tooltips of the molecular viewer are full sentences in sentence case that end with a period, and every referenced button, key, file, or value is enclosed in single quotes in the middle of the sentence, e.g. "The 'Add H' button fills the open valences." Labels of buttons, checkboxes, menus, headers, and other widgets, and short status lines next to values, are not sentences and use title case with lowercase articles, conjunctions, and prepositions.

## Documentation & Markdown Style
- **Math Formatting:** Use `\mathbf{}` for matrices/vectors and normal font for operators (e.g., `\hat{H}`). Do not add unnecessary whitespace inside equations.
- **Math Blocks:** Ensure `$$` delimiters are on separate lines surrounded by empty lines.
- **Flow:** Integrate equations grammatically into sentences without introducing them with colons or unnecessary bullet points.
- **Line Wrapping:** Do not wrap lines in documentation text; write each paragraph as a single continuous line.
