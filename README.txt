ISS project 2026/2027
Author: Lukáš Sofka (xsofkal00)

DESCRIPTION
    The goal of this project was to decode a hidden message in an audio recording (xsofkal00.wav). For this project, I personally chose the Julia programming language. The script finds the synchronization section, measures the phases of both carriers in each symbol and converts the values to characters. The script is not fully automated, since the search range and the message length were approximated from the spectrogram. However, it is able to decode the message as instructed in the assignment.

FILES
    main.jl        - main program
    Project.toml   - list of required Julia packages
    Manifest.toml  - list of exact package versions
    xsofkal00.wav  - audio file
    README.txt

REQUIREMENTS
    Julia 1.13 (tested with julia version 1.13.3)
    Install Julia with juliaup (Juliaup 1.24.0) - (official installer): https://julialang.org/downloads/

    Linux:    curl -fsSL https://install.julialang.org | sh
    Windows:  https://julialang.org/downloads/

INSTALLATION (in the same directory as the main.jl)
    julia --project=. -e "import Pkg; Pkg.instantiate()"

RUNNING
    julia --project=. main.jl

OUTPUT
    Console: process messages, the decoded message

    Files:
        zprava.txt
        ./img/candidates_errors.png
        ./img/spectrogram.png
        ./img/phase_histograms.png
        ./img/symbol_magnitudes.png
        ./img/sync_spectra.png

TESTED ON
    Arch Linux              (Julia 1.13.3)
    clean Ubuntu in Docker  (Julia 1.13.4)
