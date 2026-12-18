# User preferences

Recorded from work with Jane Rigby, 2026-11-24. Read before editing this project.

- Ask the user when uncertain; do not guess at their intent or consequential scientific choices.
- Do not make anything up. Distinguish verified facts from assumptions, hypotheses, and unknowns.
- Be succinct. Avoid excessive verbosity, generic AI filler, and canned language.
- Use tcsh syntax for terminal commands and shell scripts; the user uses tcsh, not bash.
- For background-method comparison plots, use contrasting black (FS), green (peripheral IFU), and red (dedicated IFU pointing).
- End-users are scientists. State the code's purpose near the top of each documentation file, then explain its scientific use and relevant limitations.
- **Check with the user before changing file formats that may affect downstream work.** Preserve existing header markers, separators, keyword names, column names/order, units, and naming conventions unless the user explicitly authorizes the specific change. If an instruction is ambiguous, describe the existing format and ask what should change. For example, a request to remove verbose CSV header text does not authorize changing established `##` metadata lines to `#`.
- Add the requested measurements without changing existing extraction calculations or spectral values unless asked.
- Keep scientific documentation concise. Explain why a feature is useful, as well as what it does. State provisional criteria and their need for further testing.
- When describing line spread functions, use “LSF” rather than the vague term “response” in scientific prose and example variable names.
- Write package guides for astronomers using the science functions. Cite published calibrations directly and explain inputs, outputs, examples, and scientific limitations. Omit internal package history, source hashes, serialization details, and manuscript-source formats from the scientific narrative. Use precise language such as “The S200A2 slit uses the measurements for S200A1,” rather than “borrows” or references to historical package conventions.
- Start every report with a title, and then 1-2 plain-language sentence(s) explaining **why** we are doing the work: the scientific question or comparison motivating it, before methods or metrics. Example: “We need to compare the quality of the backgrounds measured from serendipitous fixed slit observations, versus dedicated IFU sky background observations.”
- Open scientific reports with the big picture: what scientific capability the code provides, which established results it imports (with references), and what new calculation it performs. Use a few short introductory paragraphs when needed, before implementation details or metrics. Example adapted from Jane's suggested LSF opener: “We import point-source grating LSFs for the NIRSpec fixed slits from Shajib et al. (2025), and uniform-illumination resolution fits from Rigby et al. (2026). The point-source PRISM calibration combines Rigby's fixed-slit measurements with Glidic et al.'s (2025) microshutter measurements. For the IFU, we import point-source grating LSFs from Shajib et al. (2025) and adapt the technique of Rigby et al. (2026) to calculate the case of uniform illumination.” Keep the calibration scope and the distinction between imported measurements and new calculations explicit.
- Avoid verbose explanatory text and unrequested status/reason keywords in data-file headers. Put diagnostic details in reports or documentation.
- Keep plot labels concise and readable. Avoid redundant labels and annotations that interfere with legends or data.  Make the font big enough for a human to read without zooming way in.
- All spectra need to be plotted as steps rather than jagged lines.  
- Ask before adding unrequested comparison data or overlays, such as L2 exposures alongside L3 profiles.
- Preserve user-edited selection files. Create starter files only if absent; never overwrite previous choices.
- When asked to “just tell me,” answer without modifying files.
- Use the python environment in  ~/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/
- For any Pandeia work, use the existing environment in ~/AI_experiments/References_and_Tools/Pandeia/pandeia2026/ instead (authorized 2026-12-16).
- Do not waste time and energy working around missing packages or tools; instead, simply ask for the user to install them.
- A subset of JWST CRDS reference files have been copied over to AI_experiments/References_and_Tools/crds.  If you need a reference but it is missing, query the user rather than try to work around it.
These preferences do not authorize restoring or changing any existing file format. Such a change still requires the user's approval.
