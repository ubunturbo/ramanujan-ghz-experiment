"""
Analysis Module for Ramanujan-LCFT-FSIG Experiment
===================================================

This module provides tools for analyzing GHZ experiment results,
including model comparison between elliptic and linear noise models.

Author: Takayuki Takagi
License: MIT
"""

import numpy as np
from scipy.special import ellipk
from scipy.optimize import curve_fit
from typing import List, Dict, Tuple, Optional
import matplotlib.pyplot as plt
from dataclasses import dataclass


# Constants
LAMBDA3_STAR = 3 / (2 * np.pi**2)  # ≈ 0.1520


@dataclass
class ModelFit:
    """Results from model fitting."""
    name: str
    params: Dict[str, float]
    residuals: np.ndarray
    chi_squared: float
    aic: float
    bic: float
    r_squared: float


def lambda3_elliptic(x: float) -> float:
    """
    Theoretical structural constant from elliptic integral.
    
    λ₃(x) = 3 / (8 K(√x)²)
    
    Parameters
    ----------
    x : float
        Decoherence parameter
    
    Returns
    -------
    float
        Structural constant
    """
    if x < 0 or x >= 1:
        return np.nan
    K = ellipk(x)
    return 3 / (8 * K**2)


def lambda3_linear(x: float, alpha: float) -> float:
    """
    Linear noise model.
    
    λ₃(x) = λ₃* (1 - αx)
    
    Parameters
    ----------
    x : float
        Decoherence parameter
    alpha : float
        Linear coefficient
    
    Returns
    -------
    float
        Structural constant
    """
    return LAMBDA3_STAR * (1 - alpha * x)


def fit_linear_model(x_data: np.ndarray, lambda3_data: np.ndarray) -> ModelFit:
    """
    Fit linear noise model to data.
    
    Parameters
    ----------
    x_data : np.ndarray
        Decoherence parameters
    lambda3_data : np.ndarray
        Measured structural constants
    
    Returns
    -------
    ModelFit
        Fitting results
    """
    def model(x, alpha):
        return LAMBDA3_STAR * (1 - alpha * x)
    
    popt, _ = curve_fit(model, x_data, lambda3_data)
    alpha = popt[0]
    
    # Predictions
    predictions = model(x_data, alpha)
    residuals = lambda3_data - predictions
    
    # Statistics
    n = len(x_data)
    k = 1  # Number of parameters
    ss_res = np.sum(residuals**2)
    ss_tot = np.sum((lambda3_data - np.mean(lambda3_data))**2)
    
    chi_squared = ss_res
    r_squared = 1 - ss_res / ss_tot
    
    # Information criteria
    log_likelihood = -n/2 * np.log(2 * np.pi * ss_res / n) - n/2
    aic = 2 * k - 2 * log_likelihood
    bic = k * np.log(n) - 2 * log_likelihood
    
    return ModelFit(
        name='Linear',
        params={'alpha': alpha},
        residuals=residuals,
        chi_squared=chi_squared,
        aic=aic,
        bic=bic,
        r_squared=r_squared
    )


def fit_elliptic_model(x_data: np.ndarray, lambda3_data: np.ndarray) -> ModelFit:
    """
    Evaluate elliptic model fit (parameter-free).
    
    The elliptic model has no free parameters:
    λ₃(x) = 3 / (8 K(√x)²)
    
    Parameters
    ----------
    x_data : np.ndarray
        Decoherence parameters
    lambda3_data : np.ndarray
        Measured structural constants
    
    Returns
    -------
    ModelFit
        Fitting results
    """
    # Predictions from theory (no fitting)
    predictions = np.array([lambda3_elliptic(x) for x in x_data])
    residuals = lambda3_data - predictions
    
    # Statistics
    n = len(x_data)
    k = 0  # No free parameters
    ss_res = np.sum(residuals**2)
    ss_tot = np.sum((lambda3_data - np.mean(lambda3_data))**2)
    
    chi_squared = ss_res
    r_squared = 1 - ss_res / ss_tot
    
    # Information criteria
    # For parameter-free model, use residual variance
    log_likelihood = -n/2 * np.log(2 * np.pi * ss_res / n) - n/2
    aic = 2 * k - 2 * log_likelihood
    bic = k * np.log(n) - 2 * log_likelihood
    
    return ModelFit(
        name='Elliptic',
        params={},
        residuals=residuals,
        chi_squared=chi_squared,
        aic=aic,
        bic=bic,
        r_squared=r_squared
    )


def compare_models(x_data: np.ndarray, lambda3_data: np.ndarray) -> Dict:
    """
    Compare elliptic and linear models using AIC/BIC.
    
    Parameters
    ----------
    x_data : np.ndarray
        Decoherence parameters
    lambda3_data : np.ndarray
        Measured structural constants
    
    Returns
    -------
    Dict
        Comparison results
    """
    elliptic_fit = fit_elliptic_model(x_data, lambda3_data)
    linear_fit = fit_linear_model(x_data, lambda3_data)
    
    delta_aic = linear_fit.aic - elliptic_fit.aic
    delta_bic = linear_fit.bic - elliptic_fit.bic
    
    # Interpretation
    if delta_aic > 2:
        aic_preference = "Elliptic strongly preferred"
    elif delta_aic > 0:
        aic_preference = "Elliptic slightly preferred"
    elif delta_aic > -2:
        aic_preference = "Linear slightly preferred"
    else:
        aic_preference = "Linear strongly preferred"
    
    return {
        'elliptic': elliptic_fit,
        'linear': linear_fit,
        'delta_aic': delta_aic,
        'delta_bic': delta_bic,
        'aic_interpretation': aic_preference,
        'preferred_model': 'Elliptic' if delta_aic > 0 else 'Linear'
    }


def reconstruct_pi(lambda3: float) -> float:
    """
    Reconstruct π from measured structural constant.
    
    π = √(3 / (2λ₃))
    
    Parameters
    ----------
    lambda3 : float
        Measured structural constant
    
    Returns
    -------
    float
        Reconstructed value of π
    """
    return np.sqrt(3 / (2 * lambda3))


def plot_results(x_data: np.ndarray, lambda3_data: np.ndarray, 
                 save_path: Optional[str] = None):
    """
    Create comprehensive result plots.
    
    Parameters
    ----------
    x_data : np.ndarray
        Decoherence parameters
    lambda3_data : np.ndarray
        Measured structural constants
    save_path : str, optional
        Path to save figure
    """
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    
    # Theory curve
    x_theory = np.linspace(0, 0.5, 200)
    lambda3_theory = [lambda3_elliptic(x) for x in x_theory]
    
    # Model fits
    comparison = compare_models(x_data, lambda3_data)
    linear_alpha = comparison['linear'].params['alpha']
    lambda3_linear_curve = [lambda3_linear(x, linear_alpha) for x in x_theory]
    
    # Plot 1: λ₃(x) with data
    ax1 = axes[0, 0]
    ax1.plot(x_theory, lambda3_theory, 'b-', linewidth=2, label='Elliptic: 3/(8K(√x)²)')
    ax1.plot(x_theory, lambda3_linear_curve, 'r--', linewidth=2, label=f'Linear: λ₃*(1-{linear_alpha:.2f}x)')
    ax1.axhline(y=LAMBDA3_STAR, color='gray', linestyle=':', label=f'λ₃* = {LAMBDA3_STAR:.4f}')
    ax1.plot(x_data, lambda3_data, 'go', markersize=10, label='Experiment')
    ax1.set_xlabel('x (decoherence parameter)', fontsize=12)
    ax1.set_ylabel('λ₃(x)', fontsize=12)
    ax1.set_title('Structural Constant vs Decoherence', fontsize=14)
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    
    # Plot 2: Residuals
    ax2 = axes[0, 1]
    ax2.bar(np.arange(len(x_data)) - 0.15, comparison['elliptic'].residuals, 
            width=0.3, label='Elliptic', color='blue', alpha=0.7)
    ax2.bar(np.arange(len(x_data)) + 0.15, comparison['linear'].residuals,
            width=0.3, label='Linear', color='red', alpha=0.7)
    ax2.axhline(y=0, color='black', linestyle='-')
    ax2.set_xlabel('Data point', fontsize=12)
    ax2.set_ylabel('Residual', fontsize=12)
    ax2.set_title('Model Residuals', fontsize=14)
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    
    # Plot 3: π reconstruction
    ax3 = axes[1, 0]
    pi_reconstructed = [reconstruct_pi(l) for l in lambda3_data]
    pi_theory = [reconstruct_pi(lambda3_elliptic(x)) for x in x_theory]
    ax3.plot(x_theory, pi_theory, 'purple', linewidth=2, label='Theory')
    ax3.axhline(y=np.pi, color='red', linestyle='--', label=f'π = {np.pi:.4f}')
    ax3.plot(x_data, pi_reconstructed, 'go', markersize=10, label='Experiment')
    ax3.set_xlabel('x (decoherence parameter)', fontsize=12)
    ax3.set_ylabel('Reconstructed π', fontsize=12)
    ax3.set_title('π Reconstruction from λ₃', fontsize=14)
    ax3.legend()
    ax3.grid(True, alpha=0.3)
    
    # Plot 4: Model comparison summary
    ax4 = axes[1, 1]
    ax4.axis('off')
    
    summary = f"""
    MODEL COMPARISON SUMMARY
    ========================
    
    Elliptic Model: λ₃(x) = 3/(8K(√x)²)
      χ² = {comparison['elliptic'].chi_squared:.6f}
      R² = {comparison['elliptic'].r_squared:.4f}
      AIC = {comparison['elliptic'].aic:.2f}
      BIC = {comparison['elliptic'].bic:.2f}
    
    Linear Model: λ₃(x) = λ₃*(1 - αx)
      α = {linear_alpha:.4f}
      χ² = {comparison['linear'].chi_squared:.6f}
      R² = {comparison['linear'].r_squared:.4f}
      AIC = {comparison['linear'].aic:.2f}
      BIC = {comparison['linear'].bic:.2f}
    
    ΔAIC = {comparison['delta_aic']:.2f}
    ΔBIC = {comparison['delta_bic']:.2f}
    
    Interpretation: {comparison['aic_interpretation']}
    Preferred Model: {comparison['preferred_model']}
    """
    
    ax4.text(0.1, 0.5, summary, transform=ax4.transAxes, fontsize=11,
             verticalalignment='center', family='monospace',
             bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"Figure saved to {save_path}")
    
    plt.show()


def print_summary(x_data: np.ndarray, lambda3_data: np.ndarray):
    """Print analysis summary to console."""
    comparison = compare_models(x_data, lambda3_data)
    
    print("\n" + "="*60)
    print("RAMANUJAN-LCFT-FSIG ANALYSIS SUMMARY")
    print("="*60)
    
    print(f"\nTheoretical λ₃* = {LAMBDA3_STAR:.6f}")
    
    print("\n--- Data Points ---")
    for i, (x, l3) in enumerate(zip(x_data, lambda3_data)):
        pi_rec = reconstruct_pi(l3)
        print(f"  Point {i+1}: x={x:.4f}, λ₃={l3:.6f}, π_rec={pi_rec:.4f}")
    
    print("\n--- Model Comparison ---")
    print(f"  ΔAIC = {comparison['delta_aic']:.2f}")
    print(f"  ΔBIC = {comparison['delta_bic']:.2f}")
    print(f"  {comparison['aic_interpretation']}")
    print(f"  Preferred: {comparison['preferred_model']} model")
    
    if comparison['delta_aic'] > 2:
        print("\n  ✓ Strong evidence for Ramanujan modular structure!")
    elif comparison['delta_aic'] > 0:
        print("\n  ~ Weak evidence for elliptic model. More data needed.")
    else:
        print("\n  ✗ Linear model preferred. Hypothesis not confirmed.")


if __name__ == '__main__':
    # Example with simulated data
    print("Testing analysis module with simulated data...")
    
    # Simulated experimental data (with noise)
    x_test = np.array([0.02, 0.05, 0.10, 0.15, 0.20, 0.30])
    
    # Generate "experimental" data from elliptic model + noise
    np.random.seed(42)
    noise = np.random.normal(0, 0.001, len(x_test))
    lambda3_test = np.array([lambda3_elliptic(x) for x in x_test]) + noise
    
    # Run analysis
    print_summary(x_test, lambda3_test)
    plot_results(x_test, lambda3_test, save_path='figures/analysis_test.png')
