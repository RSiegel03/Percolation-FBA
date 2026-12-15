"""One module per paper figure. Each has inputs(), make(target) -> Figure, report(r) (text),
summary() -> dict of the numbers the paper quotes, and main() (render + style.save_fig).

    python -m percfba.figures.fig03_complexity      # same as python figures/fig03_complexity.py
"""
FIGURES = [
    "fig00_base_structure", "fig01_meanfield_synthetic", "fig02_meanfield_fitted", "fig03_complexity", "fig04_richness",
    "fig05_phase", "fig06_random_outcomes", "fig07_random_structure", "fig08_targeted",
    "figA1_degree_distributions", "figA2_zipf_fit", "figA3_growth_rate",
]
