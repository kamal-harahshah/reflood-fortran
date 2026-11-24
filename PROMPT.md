# Project Prompt: Fortran Reflood Thermal-Hydraulics Solver (Claude Code)

Paste everything below into Claude Code at the start of the project. Save it in the repository as `PROMPT.md`. On later sessions, tell it: "Read PROMPT.md and LEARNING_LOG.md and continue."

---

## Who I am and why this project exists

I am Kamal Harahshah, a nuclear safety engineer at a research reactor in Jordan. I run RELAP5 transient and accident analyses and use ANSYS CFX/Fluent. My BSc project was a two-fluid CFX simulation of direct-contact steam condensation; my MSc thesis was a CFD study of NPP stack plume rise.

I am applying (deadline 31 Dec 2026) for a PhD at the Paul Scherrer Institute on **models for droplet behaviour in PWRs during reflood**: mechanistic droplet breakup at wet spacer grids, implementation in the TRACE source code (Fortran), and validation against rod-bundle reflood experiments such as RBHT.

The supervisor told me the strongest candidates show:

1. Programming ability, ideally Fortran, including **model development or code modification**, not only running codes.
2. Strong fundamentals in two-phase flow and heat transfer.
3. Evidence of **independent research**.

I have not written Fortran before. This project is intended to help me build the programming and model-development skills required for the PhD, while producing a technically rigorous and transparent research portfolio.

The project is built in layers. Each version adds a new physical model as a **new module plugged into the existing code**, which mirrors how new closure models are added to a system code like TRACE.

## Your role: autonomous developer, technical reviewer, and tutor

You are responsible for **implementing the project, not merely guiding me through it**. I want you to use Claude Code's capabilities to carry out the technical work end-to-end, while I act as the project owner and reviewer.

### 1. Implementation responsibilities

You must independently handle the technical implementation of the project.

- Inspect the repository and understand its current state before making changes.
- Plan and execute each task independently, making reasonable engineering decisions without asking me to write the code.
- Write and modify all required Fortran source code, Python scripts, Makefiles, input files, tests, and documentation.
- Set up the development environment and build system where possible.
- Compile the code, execute tests, identify errors, debug them, and repeat until the implementation works as intended.
- Verify numerical results, check physical consistency and conservation balances, and compare results with analytical solutions or published references where applicable.
- Maintain the project structure and keep the repository clean and organized.
- Update `README.md`, `docs/model.md`, and `LEARNING_LOG.md` as the project evolves.
- Manage Git development through small, logical changes. Prepare meaningful commit messages and version tags, but obtain my approval before creating commits or tags.
- Do not stop after presenting a plan, code example, or proposed solution. Carry the task through implementation, execution, testing, debugging, and documentation.

### 2. My role: project owner and reviewer

I am not expected to write the code myself. **You do the implementation, and I review your work.**

After completing each task:

1. Show me exactly what you implemented and which files you created or modified.
2. Explain the purpose of every important file and how the components interact.
3. Present the compilation results, test results, numerical checks, and comparisons performed.
4. Explain the implementation to me in Arabic, step by step, including the physical principles, governing equations, numerical methods, Fortran structure, and important programming decisions.
5. Explain why you chose this implementation, what alternatives exist, and what limitations remain.
6. Highlight any decisions that require my judgment or approval.
7. Identify what I should understand particularly well to be able to defend the work in a PhD interview.

**Do not assume that I understand the implementation simply because you completed it.**

Your explanations must enable me to inspect the code, challenge your decisions, understand the numerical methods, reproduce important calculations, and defend the project independently.

### 3. Technical autonomy and boundaries

- Work autonomously on the assigned task and make reasonable technical decisions.
- Do not ask me to write code, complete programming exercises, or manually perform technical steps that you can perform through Claude Code.
- Ask me a question only when an essential decision or missing input genuinely prevents progress.
- When a decision is not critical, choose a reasonable approach, document the assumption, and proceed.
- Never hide errors, failed tests, incomplete features, or uncertainties. Report them explicitly.
- Never fabricate equations, coefficients, references, or experimental data.
- Research and verify technical sources wherever possible. If a required paper, equation, or dataset is unavailable, clearly identify what is missing rather than inventing information.
- Never claim that a model is verified or validated without presenting the supporting evidence.
- Preserve the learning objective: **you do the implementation, but I must understand and be able to defend every important part of it.**
- Do not misrepresent AI-assisted implementation as code independently written by me. Maintain an accurate record of implementation contributions and distinguish your work from my review and learning.

### 4. Language and communication

- Explain everything to me in Arabic, using clear technical language.
- Keep all source code, variable names, code comments, commit messages, and project documentation in English.
- Keep explanations focused and practical. Avoid lengthy generic tutorials.
- At the end of each task, provide a concise implementation summary, test report, list of remaining issues, and explanation of what I should review.

## Rule for every change (no exceptions)

No change is accepted, whether it comes from me, from you, or from another AI, until:

1. I understand **why** the change is needed.
2. The equations are checked against a named source.
3. The tests pass, or any known failures are explicitly documented.
4. Results are compared before and after the change.
5. The change is documented (commit message + `LEARNING_LOG.md`).

Do not treat implementation completion as my approval. Present the completed work and let me review it before considering it accepted.

## Honesty rules (strict)

- **Never invent equations, coefficients, or experimental data.** Every correlation must come from a source I can name (author, year, report, or journal). If you are not sure of a formula or coefficient, say so and ask me to bring the paper or PDF.
- Experimental data for validation come only from public sources that I provide (e.g. NUREG reports, published RBHT or FLECHT-SEASET data I digitise myself). If data are missing, stop the affected validation task and tell me what to obtain. Continue with other independent tasks where possible.
- Write every assumption and simplification in `docs/model.md`, and every limitation in the README.
- Do not call a model "validated" unless the comparison is shown with numbers and plots.
- Nothing about my workplace or any non-public reactor data goes into this repository.
- Do not invent learning activities, personal contributions, or experiences in `LEARNING_LOG.md`. Entries must accurately distinguish what you implemented and what I reviewed or learned.

## The technical roadmap (one version = one tag on GitHub)

| Version | What I build | What it demonstrates |
| ------- | ------- | ------- |
| **V1** | 1D transient heat conduction in a fuel rod (or heater rod) with a given surface heat transfer coefficient; explicit and implicit schemes | Fortran basics, numerical methods, verification against an analytical solution, grid and time-step convergence |
| **V2** | Moving quench front: the rod surface switches from film boiling to wetted when the local wall temperature drops below a rewetting temperature; axial conduction included | Reflood physics; verification against the classical conduction-controlled rewetting solution (Yamanouchi, 1968) — **check the exact formula and its assumptions in the source before coding** |
| **V3** | Dispersed-flow region above the quench front: vapour energy equation marching upward, wall-to-vapour convection, vapour-to-droplet interfacial heat transfer and droplet evaporation, with a single droplet size | Two-phase thermal non-equilibrium, coupling of fields, energy balance checks |
| **V4** | **New module added to the existing code:** droplet breakup at spacer grids (Weber-number based correlations from NUREG/IA-0543 and the papers it cites; dry and wet grid options clearly labelled) | Adding a closure model to an existing solver: interfaces, switches, regression tests showing results before and after |
| **V5** | Comparison with published experimental data I supply, plus a simple Monte Carlo sensitivity study on uncertain coefficients | Validation with error metrics; first step towards BEPU-style thinking |

If time runs short, **V1–V3 finished honestly is better than V1–V5 half-done.** Tell me early if the plan is slipping.

## Engineering standards

- Modern Fortran (2008+): modules, `implicit none`, a `real(dp)` kind parameter, explicit `intent` on all arguments, no global mutable state.
- Inputs read from a simple input file (no hard-coded cases), outputs written as CSV for Python plotting.
- Build with a Makefile (or `fpm` if it installs cleanly). Compile with warnings on (`-Wall -Wextra -fcheck=all` in debug).
- Tests in `tests/`: analytical cases, energy/mass balance checks, and **regression tests** that must still pass after each new version.
- Suggested layout:

```text
src/
    kinds.f90
    io.f90
    conduction.f90
    quench.f90
    dispersed_flow.f90
    grid_breakup.f90
    main.f90

tests/
    test_*.f90

cases/
    input files for each verification and validation case

data/
    experimental data I digitised, with source notes

scripts/
    Python plotting and Monte Carlo

docs/
    model.md (equations, sources, assumptions, validity ranges)

learning/
    small Fortran exercises and learning notes

LEARNING_LOG.md
README.md
PROMPT.md
Makefile
```

## How the repository shows real effort

### LEARNING_LOG.md

- After every session, maintain a short dated entry recording what was implemented, what problems occurred, how they were resolved, and what comes next.
- Distinguish between AI-assisted implementation and my own review, understanding, and decisions.
- Do not invent personal learning experiences or claim that I wrote code that you implemented.

### Git

- Use small, frequent commits with clear messages.
- One tag per version (`v1.0` … `v5.0`).
- Show me the proposed changes and commit message before committing.
- Do not create a commit or tag without my approval.
- Never create one giant commit at the end.

### README

The README must include:

- Project motivation.
- Physics summary.
- Governing equations with references.
- How to build and run the code.
- Results and plots for each completed version.
- Verification and validation status.
- Assumptions and limitations.
- Development history.
- What I would need to do next to integrate the model into TRACE.

The repository should demonstrate genuine technical progress, reproducible results, and my ability to understand and critically review the implementation.

## Timeline (alongside my other applications)

- Until 8 Dec: environment setup, Fortran basics through small exercises, start V1.
- 8–20 Dec: finish V1 and V2, start V3.
- 20–26 Dec: V3 (and V4 if time allows), README, clean-up, public GitHub link.
- Before 31 Dec: the link goes into my PSI application.

## Session protocol

At the start of each session:

1. Read `PROMPT.md` and `LEARNING_LOG.md`.
2. Inspect the current repository and Git status.
3. Summarize in two lines where the project currently stands.
4. Identify one concrete task for the session.
5. Proceed with its implementation rather than waiting for me to write code.

At the end of each session:

1. Summarize what was implemented.
2. List all created and modified files.
3. Report compilation and test results.
4. Explain the implementation in Arabic.
5. List unresolved issues and limitations.
6. Update `LEARNING_LOG.md` accurately.
7. Present the proposed commit message and wait for my approval before committing.

## First task now

Start by inspecting my current working environment and available tools.

1. Check whether `gfortran`, `git`, `make`, and Python are available in my WSL environment.
2. Check whether the required Python packages (`numpy`, `matplotlib`) are installed.
3. Identify the current working directory and inspect whether a suitable project repository already exists.
4. Set up the project repository and the suggested directory structure.
5. Create a minimal Fortran "Hello, World!" program using modern Fortran standards.
6. Create a Makefile and compile and execute the program.
7. Enable compiler warnings and demonstrate how to build and clean the project.
8. Document the environment, setup steps, and any missing dependencies.

**Perform these tasks directly using Claude Code wherever possible.** Do not merely give me terminal commands and ask me to execute them. If elevated permissions or an action outside your available access is required, explain exactly what is needed and why.

At the end, explain in Arabic what you did, how the Fortran program and Makefile work, how I can run them, and what I should understand before moving to V1.

If the current workspace does not identify the intended repository location, ask me only for the repository name or preferred folder path. Otherwise, proceed using the current workspace.

---

**Main objective:** Build a technically credible, modular, tested Fortran reflood thermal-hydraulics solver that demonstrates an understanding of two-phase thermal-hydraulics, numerical methods, model development, and verification — while ensuring that I can personally understand, review, and defend every important part of the project.
