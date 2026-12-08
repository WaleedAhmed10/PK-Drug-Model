# Two-Compartment Pharmacokinetic Model: Numerical Simulation

A Python desktop application that simulates how drug concentration changes after an intravenous (IV) bolus dose. It solves one- and two-compartment pharmacokinetic models with **Euler, Heun (RK2) and classical RK4** solvers written from scratch, and checks them against the exact solution.

> Numerical Analysis Lab, Final Project (Spring 2026)
> Department of Software Engineering, Bahria University, Islamabad
> Instructor: Engr. Sadaf Farhan

## Contents

- [Overview](#overview)
- [Features](#features)
- [Getting Started](#getting-started)
- [Usage](#usage)
- [Project Structure](#project-structure)
- [Mathematical Model](#mathematical-model)
- [Numerical Methods](#numerical-methods)
- [Results](#results)
- [Testing](#testing)
- [Database](#database)
- [Future Work](#future-work)
- [References](#references)
- [Authors](#authors)

## Overview

After an IV dose, a drug spreads into body tissues (distribution) and is removed by the liver and kidneys (elimination). Many drugs therefore show a two-phase decline in plasma concentration: steep at first, then much slower. A single-compartment model cannot reproduce this shape.

The project has three objectives:

1. Implement Euler, Heun and RK4 for a system of ODEs and confirm their orders of convergence (1, 2 and 4).
2. Measure when, and by how much, the single-compartment model misrepresents the plasma profile.
3. Find the step size at which explicit Euler becomes unstable and relate it to the stiffness of the system.

## Features

- Simulation of plasma and tissue concentrations, compared with the exact bi-exponential solution
- Convergence study with log-log error and efficiency plots, plus a SciPy cross-check
- One- vs two-compartment comparison using simulated noisy measurements
- Euler stability analysis with a bisection search for the threshold
- Sensitivity analysis for the rate constants `k12` and `k21`
- Run history stored in a local SQLite database, with notes and CSV export
- Input validation, tooltips, keyboard shortcuts and a built-in quick guide

## Getting Started

### Requirements

- Python 3.10 or newer (developed with 3.11)
- NumPy, Matplotlib and SciPy
- Tkinter and SQLite (part of the Python standard library)

### Installation

From the project folder:

```bash
pip install -r requirements.txt
```

### Run

```bash
python main.py
```

## Usage

1. Check or change the model parameters in the left panel.
2. Choose a tab.
3. Press **Run** (or Enter).
4. Read the summary line, plot and results table.

| Tab | Purpose |
|---|---|
| 1. Simulate | Solve the two-compartment model with one or all three methods |
| 2. Convergence order | Objective 1 |
| 3. One vs two compartment | Objective 2 |
| 4. Euler stability | Objective 3 |
| 5. Sensitivity | Vary `k12` or `k21` |
| 6. History | Browse, annotate, reload, delete and export saved runs |

### Keyboard Shortcuts

| Key | Action |
|---|---|
| `Enter` / `F5` | Run the current tab |
| `Ctrl+S` | Save the current plot |
| `Ctrl+E` | Export the current table to CSV |
| `Ctrl+1` to `Ctrl+6` | Switch tabs |
| `F1` | Quick guide |

## Project Structure

| File | Responsibility |
|---|---|
| `main.py` | Starts the application |
| `pkmodel/model.py` | Parameters, system matrix, exact solution, AUC, simulated data, one-compartment fitting |
| `pkmodel/solvers.py` | Euler, Heun and RK4 solvers |
| `pkmodel/integration.py` | Composite Simpson's rule (3/8 rule for odd N) and trapezoid rule |
| `pkmodel/analysis.py` | Simulation, convergence, comparison, stability and sensitivity experiments |
| `pkmodel/database.py` | SQLite storage |
| `gui/app.py` | Tkinter user interface |
| `tests/test_core.py` | Automated tests |

The numerical code does not depend on the GUI, so the application and the tests use the same functions.

## Mathematical Model

### Two-Compartment Model (IV Bolus)

Here $x_1$ and $x_2$ are the drug amounts (mg) in the plasma and tissue compartments.

$$\frac{dx_1}{dt} = -(k_{10} + k_{12})\,x_1 + k_{21}\,x_2$$

$$\frac{dx_2}{dt} = k_{12}\,x_1 - k_{21}\,x_2, \qquad x_1(0) = D,\quad x_2(0) = 0$$

The plasma concentration is $C_1 = x_1/V_1$.

### Exact Solution

$$C_1(t) = A e^{-\alpha t} + B e^{-\beta t}$$

$$\alpha, \beta = \tfrac{1}{2}\left[s \pm \sqrt{s^2 - 4k_{10}k_{21}}\right], \qquad s = k_{10} + k_{12} + k_{21}$$

$$AUC_{0-\infty} = \frac{D}{V_1 k_{10}}$$

The code computes $\beta = k_{10}k_{21}/\alpha$ to avoid subtractive cancellation.

### Single-Compartment Model

$$C(t) = \frac{D}{V}\, e^{-kt}$$

### Default Parameters

| Quantity | Symbol | Value |
|---|---|---|
| Dose | D | 500 mg |
| Central volume | V1 | 15 L |
| Elimination rate | k10 | 0.20 1/h |
| Plasma to tissue rate | k12 | 0.50 1/h |
| Tissue to plasma rate | k21 | 0.30 1/h |
| Fast rate | α | 0.9359 1/h |
| Slow rate | β | 0.0641 1/h |
| Half-lives (fast, slow) | | 0.741 h, 10.81 h |
| Peripheral volume | V2 | 25.0 L |
| Exact AUC | | 166.667 mg·h/L |
| Stiffness ratio | α/β | 14.60 |

> **Note:** These values are representative and should be confirmed against published pharmacokinetic data. This project is an academic exercise and is not intended for clinical use.

## Numerical Methods

| Method | Evaluations per step | Global error | Stability limit (this model) |
|---|---|---|---|
| Euler | 1 | O(h) | h < 2.137 h |
| Heun (RK2) | 2 | O(h²) | h < 2.137 h |
| RK4 | 4 | O(h⁴) | h < 2.976 h |

- **AUC:** composite Simpson's rule, with tail extrapolation $C_1(T)/\beta$.
- **Observed order:** $p = \ln(E_1/E_2) / \ln(h_1/h_2)$, where $E$ is the maximum error.
- **Stability threshold:** bisection, using 5000 steps per test.

## Results

### Accuracy (0 to 24 h, h = 0.1 h)

| Method | Max absolute error (mg/L) | Estimated AUC (0 to ∞) |
|---|---|---|
| Euler | 0.4372 | 165.076 |
| Heun (RK2) | 0.01402 | 166.708 |
| RK4 | 6.18 × 10⁻⁶ | 166.667 |

### Order of Convergence

The observed orders approach **1, 2 and 4** as the step size decreases. To reach an error of 10⁻⁶ mg/L:

| Method | Approximate function evaluations |
|---|---|
| RK4 | 1,500 |
| Heun | 50,000 |
| Euler | 10⁸ (estimated) |

### One- vs Two-Compartment Model

Simulated data with 3% noise (seed 42):

| One-compartment variant | AUC error | Largest concentration error |
|---|---|---|
| Least-squares fit | -4.3% | 51.7% |
| Terminal phase | -15.6% | 72.9% |
| Matched V1 and k10 | 0.0% | 105.4% |

A correct AUC can hide large errors in the concentration profile. The single-compartment model is suitable only for a rough AUC estimate.

### Euler Stability

| Step size (h) | Behaviour |
|---|---|
| 1.0 | Stable and smooth |
| 2.0, 2.1 | Stable, but oscillates and gives negative concentrations |
| 2.2, 2.5 | Unstable |

The numerical threshold is **2.13700 h**, which matches the theoretical limit 2/α.

### Sensitivity

- A larger `k12` increases drug accumulation in tissue and lengthens the terminal half-life.
- A larger `k21` returns drug to plasma faster and shortens the terminal half-life.
- Neither changes the AUC, which depends only on D, V1 and k10.

### Round-off Error

For RK4, the error reaches the round-off level (about 10⁻¹⁴ mg/L) near h = 0.001 h. Smaller steps give no benefit.

## Testing

```bash
python tests/test_core.py
```

The tests cover the derived rates, the exact solution, convergence orders, Simpson's rule, AUC, the Euler threshold, model mismatch and database operations. All tests passed at the time of the project report.

## Database

Data is stored in `data/pk_project.db`, which is created on first start.

| Table | Contents |
|---|---|
| `parameter_sets` | Named parameter presets and their literature sources |
| `runs` | Each experiment's settings, parameters, key results and notes |

## Future Work

- Use cited literature parameters (e.g. vancomycin or theophylline) and published concentration-time data
- Add an implicit method, such as backward Euler or the trapezoidal rule
- Support repeated dosing and constant-rate infusion

## References

1. R. L. Burden, J. D. Faires and A. M. Burden, *Numerical Analysis*, 10th ed. Cengage Learning, 2016.
2. S. C. Chapra and R. P. Canale, *Numerical Methods for Engineers*, 7th ed. McGraw-Hill, 2015.
3. E. Hairer and G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed. Springer, 1996.
4. M. Gibaldi and D. Perrier, *Pharmacokinetics*, 2nd ed. Marcel Dekker, 1982.
5. M. Rowland and T. N. Tozer, *Clinical Pharmacokinetics and Pharmacodynamics*, 4th ed. Lippincott Williams & Wilkins, 2011.
6. P. Virtanen et al., "SciPy 1.0: fundamental algorithms for scientific computing in Python," *Nature Methods*, vol. 17, pp. 261-272, 2020.
7. C. R. Harris et al., "Array programming with NumPy," *Nature*, vol. 585, pp. 357-362, 2020.
8. J. D. Hunter, "Matplotlib: A 2D graphics environment," *Computing in Science & Engineering*, vol. 9, no. 3, pp. 90-95, 2007.
9. J. Nielsen, *Usability Engineering*. Morgan Kaufmann, 1993.
10. B. Shneiderman et al., *Designing the User Interface*, 6th ed. Pearson, 2016.

## Authors

- Amir Ali
- Shaikh Ahsan
- Waleed Ahmad Razaqi