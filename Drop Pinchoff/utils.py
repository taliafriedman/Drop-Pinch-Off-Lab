"""
Utility functions for Drop Pinch-Off Lab analysis.

Provides reusable curve-fitting and plotting helpers used by both
the Region 1 and Region 2 analysis scripts.
"""

import numpy as np
from scipy import optimize
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Curve-fitting helpers
# ---------------------------------------------------------------------------

def residual(params, model_func, x, y, yerr):
    """
    Compute normalised residuals for a least-squares fit.

    Parameters
    ----------
    params : array-like
        Current parameter values.
    model_func : callable
        Model function with signature ``model_func(params, x) -> y_model``.
    x : array-like
        Independent variable data.
    y : array-like
        Dependent variable data.
    yerr : array-like
        Uncertainties on ``y``.

    Returns
    -------
    numpy.ndarray
        ``(model_func(params, x) - y) / yerr``
    """
    return (model_func(params, x) - y) / yerr


def data_fit(p0, model_func, x, y, yerr, verbose=0):
    """
    Fit ``model_func`` to data using non-linear least squares.

    Parameters
    ----------
    p0 : array-like
        Initial parameter guess.
    model_func : callable
        Model function with signature ``model_func(params, x) -> y_model``.
    x : array-like
        Independent variable data.
    y : array-like
        Dependent variable data.
    yerr : array-like
        Uncertainties on ``y``.
    verbose : int, optional
        Verbosity level passed to ``scipy.optimize.least_squares`` (default 0).

    Returns
    -------
    pf : numpy.ndarray
        Best-fit parameter values.
    pferr : numpy.ndarray
        1-sigma uncertainties on best-fit parameters, estimated from the
        covariance matrix.  ``NaN`` if the fit did not converge.
    chisq : float
        Chi-squared statistic at the best fit.  ``NaN`` if the fit failed.
    dof : int
        Degrees of freedom (``len(x) - len(p0)``).
    """
    try:
        result = optimize.least_squares(
            residual, p0, args=(model_func, x, y, yerr), verbose=verbose
        )
    except Exception as exc:
        print(f"Fit failed: {exc}")
        return np.array(p0), np.full_like(p0, np.nan), np.nan, len(x) - len(p0)

    pf = result["x"]

    try:
        # Covariance matrix from the Jacobian: C = (J^T J)^{-1}
        cov = np.linalg.inv(result["jac"].T @ result["jac"])
    except np.linalg.LinAlgError:
        print("Fit did not converge — covariance matrix is singular.")
        print("Try different initial parameter values.")
        print(f"Status code: {result['status']}")
        print(result["message"])
        return pf, np.full_like(p0, np.nan), np.nan, len(x) - len(p0)

    pferr = np.sqrt(np.diag(cov))
    dof = len(x) - len(pf)
    chisq = float(np.sum(residual(pf, model_func, x, y, yerr) ** 2))
    red_chisq = chisq / dof

    # -----------------------------------------------------------------------
    # Print fit summary
    # -----------------------------------------------------------------------
    print(f"\nConverged with chi-squared {chisq:.2f}")
    print(f"Degrees of freedom (dof) = {dof}")
    print(f"Reduced chi-squared      = {red_chisq:.2f}\n")

    header = f"{'Param #':<11} | {'Initial guess':<24} | {'Best fit':<24} | {'Uncertainty':<24}"
    print(header)
    print("-" * len(header))
    for i, (p_init, p_best, p_err) in enumerate(zip(p0, pf, pferr)):
        print(f"{i:<11} | {p_init:<24.3e} | {p_best:<24.3e} | {p_err:<24.3e}")

    return pf, pferr, chisq, dof


# ---------------------------------------------------------------------------
# Model functions
# ---------------------------------------------------------------------------

def linear(params, x):
    """
    Linear model: ``y = A * x + B``.

    Parameters
    ----------
    params : sequence of length 2
        ``[A, B]`` — slope and intercept.
    x : array-like
        Independent variable.

    Returns
    -------
    numpy.ndarray
    """
    a, b = params
    return a * np.asarray(x) + b


# ---------------------------------------------------------------------------
# Plotting helper
# ---------------------------------------------------------------------------

def plot_linear_fit(x, y, yerr, pf, pferr, chisq, dof, title,
                    xlabel, ylabel, save_path=None):
    """
    Plot data with error bars and the best-fit linear model.

    Parameters
    ----------
    x, y, yerr : array-like
        Data and uncertainties.
    pf : array-like
        Best-fit parameters ``[A, B]``.
    pferr : array-like
        Parameter uncertainties.
    chisq : float
        Chi-squared at best fit.
    dof : int
        Degrees of freedom.
    title : str
        Plot title.
    xlabel, ylabel : str
        Axis labels.
    save_path : str or None
        If provided, the figure is saved to this path at 300 dpi.

    Returns
    -------
    fig, ax : matplotlib Figure and Axes
    """
    fig, ax = plt.subplots(figsize=(10, 8))

    ax.errorbar(x, y, yerr=yerr, fmt="k.", capsize=1, label="Data")

    x_cont = np.linspace(np.min(x), np.max(x), 200)
    ax.plot(
        x_cont,
        linear(pf, x_cont),
        "r-",
        label=rf"Linear fit  $\chi^2/N = {chisq / dof:.2f}$",
    )

    # Annotation box with fit parameters
    annotation = (
        r"$\log(R) = A\,\log(f - f_0) + B$" + "\n"
        + rf"$A = {pf[0]:.2f} \pm {pferr[0]:.2f}$" + "\n"
        + rf"$B = {pf[1]:.2f} \pm {pferr[1]:.2f}$" + "\n"
        + rf"$\chi^2 = {chisq:.1f}$" + "\n"
        + rf"$N = {dof}$ (dof)" + "\n"
        + rf"$\chi^2/N = {chisq / dof:.2f}$"
    )
    ax.text(
        0.02, 0.98, annotation,
        transform=ax.transAxes,
        fontsize=11,
        verticalalignment="top",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.7),
    )

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend(loc="lower right")

    if save_path:
        fig.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"Figure saved to: {save_path}")

    return fig, ax
