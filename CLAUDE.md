# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This repository contains cell imaging analyses for LLM-guided CellProfiler feature selection. The project aims to leverage large language models to intelligently select relevant features from CellProfiler outputs for downstream analysis.

**Current Status:** Phase 2 Complete (xRFM Integration) → Planning Phase 3 (LLM-Guided Refinement)

## Quick Start for New Sessions

**IMPORTANT:** Before starting work, read these context files:

1. **`docs/PROJECT_STATUS.md`** - Current implementation status, completed features, known issues
2. **`docs/PHASE3_PLAN.md`** - Detailed plan for next phase (LLM-guided feature refinement)
3. **`docs/biological_rules_guide.md`** - Phase 1 biological validation rules
4. **`docs/adding_custom_rules.md`** - How to extend validation rules

These files contain critical context about what's been implemented and what needs to be done next.

## Environment Management

**Package Manager: Pixi (Minimalist Approach)**

This project uses Pixi for project-specific environment management with a minimalist philosophy:
- Only install packages necessary for specific functionalities
- Keep dependencies simple and up-to-date
- Install environment dependencies incrementally as new functionalities are added from different codebases

**Environment Setup:**
- Currently no dependencies are installed
- When adding new functionality, install only the required packages using Pixi
- Keep `pixi.toml` minimal and well-organized
- Regularly update dependencies to maintain compatibility

**Adding Dependencies:**
When incorporating new functionality:
1. Identify the minimal set of required packages
2. Add them to `pixi.toml` with appropriate version constraints
3. Document the purpose of each major dependency
4. Test that the environment works with minimal dependencies

## Directory Structure

```
cp_feature_llm_select/
├── data/
│   ├── raw/          # Original, immutable data (never modify)
│   ├── external/     # Third-party reference data
│   ├── interim/      # Pipeline-generated intermediate data
│   └── processed/    # Analysis outputs and workspace
├── notebooks/        # Numbered analysis notebooks (.ipynb)
├── scripts/          # Shell scripts for data import and processing
```

## Data Management

**Important Data Principles:**
- `data/raw/` is immutable - never modify original data
- `data/external/` contains third-party reference datasets
- `data/interim/` stores intermediate pipeline outputs
- `data/processed/` is your workspace for analysis results

## Architecture Notes

This is a cell imaging analysis project focused on:
- Processing CellProfiler feature outputs
- Using LLM guidance for intelligent feature selection
- Maintaining reproducible analysis pipelines through notebooks

The project structure follows a standard data science workflow with clear separation between raw data, intermediate processing, and final outputs.
