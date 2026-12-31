# refuse_misspelt_setting

**Shows.** A refusal raised after compiling and before the run, with its text. `random_walk_on_grid` has one raised when compiling, and `refuse_during_a_run` one raised in the engine.

**Reference.** The message in `options_set_by_section()` (`src/entry_points.cpp`), which matches the settings of a section with the options of the function that runs it. It is in the core, so every front end has it.
