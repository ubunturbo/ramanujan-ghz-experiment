# Ramanujan-LCFT-FSIG Triangle Correspondence

## Testing Modular Form Structure in Quantum Decoherence

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![Qiskit](https://img.shields.io/badge/Qiskit-1.0+-blueviolet.svg)](https://qiskit.org/)

## Overview

This project tests whether quantum decoherence in GHZ states follows the mathematical structure of **Ramanujan's modular forms**. We propose that the structural constant λ₃ extracted from GHZ fidelity follows:

$$\lambda_3(x) = \frac{3}{8K(\sqrt{x})^2}$$

where $K(k)$ is the complete elliptic integral of the first kind and $x = 1 - F$ (F = GHZ fidelity).

## The Triangle Correspondence

```
           RAMANUJAN
          (1/π series)
              ↑
         θ₃(1/e)⁴ = π²
              |
    ┌─────────┴─────────┐
    ↓                   ↓
  LCFT (c=-2)  ←→  FSIG/TSTT
  G(x) = 2K(√x)/π    λ₃* = 3/(2π²)
    ↑                   ↑
    └───────┬───────────┘
            ↓
      IBM Quantum
     (GHZ experiment)
```

## Key Results (Pilot Experiment)

| Metric | Value |
|--------|-------|
| Backend | IBM Torino |
| GHZ Fidelity | 0.9512 |
| Mermin Violation | 3.67 / 4 (91.7%) |
| Structural Constant λ₃ | 0.1482 |
| Ratio to λ₃* | 97.5% |
| Reconstructed π | 3.181 (1.25% error) |

## Installation

```bash
# Clone the repository
git clone https://github.com/[your-username]/ramanujan-ghz-experiment.git
cd ramanujan-ghz-experiment

# Install dependencies
pip install -r requirements.txt

# Set up IBM Quantum credentials
# Visit https://quantum.ibm.com/ to get your API token
```

## Usage

### Run GHZ Experiment with Varying Decoherence

```python
from ghz_experiment import run_decoherence_scan

# Run experiment with 7 delay settings
results = run_decoherence_scan(
    backend_name='ibm_torino',
    delay_durations=[0, 500, 1000, 2000, 4000, 8000, 16000],
    shots=30000
)
```

### Analyze Results

```python
from analysis import analyze_lambda3_curve, compare_models

# Extract structural constants
lambda3_data = analyze_lambda3_curve(results)

# Compare elliptic vs linear models
model_comparison = compare_models(lambda3_data)
print(f"AIC difference: {model_comparison['delta_aic']}")
```

## Theory

### Structural Constant

From the volume of S³:
$$\lambda_3^* = \frac{3}{2\pi^2} \approx 0.1520$$

### Elliptic Scaling Hypothesis

Decoherence parameter $x$ maps to structural constant via:
$$\lambda_3(x) = \frac{3}{8K(\sqrt{x})^2}$$

This is identical to the LCFT correlator:
$$G(x) = \frac{2}{\pi}K(\sqrt{x}) = {}_2F_1\left(\frac{1}{2}, \frac{1}{2}; 1; x\right)$$

### Ramanujan Connection

The modular parameter:
- $\tau_{\text{struct}} = i/\pi$
- $q_{\text{struct}} = e^{2\pi i \tau} = 1/e$
- $\theta_3(1/e)^4 = \pi^2$

## File Structure

```
ramanujan-ghz-experiment/
├── README.md
├── requirements.txt
├── ghz_experiment.py      # Main experiment code
├── analysis.py            # Data analysis and model comparison
├── theory.py              # Theoretical calculations
├── data/
│   └── pilot_results.json # IBM Torino pilot data
└── figures/
    └── triangle_correspondence.png
```

## Citation

If you use this code, please cite:

```bibtex
@misc{takagi2025ramanujan,
  author = {Takagi, Takayuki},
  title = {Testing the Ramanujan-LCFT Correspondence in Quantum Decoherence},
  year = {2025},
  publisher = {GitHub},
  url = {https://github.com/[your-username]/ramanujan-ghz-experiment}
}
```

## Related Work

- **TSTT (Theological-Structural Transposition Theory)**: Framework connecting formal causation to physical structure
- **FSIG (Formal-Structural Induced Gravity)**: Application to cosmological structure
- **SRTA (Semantic Responsibility Trace Architecture)**: AI system design applications

## License

MIT License - see [LICENSE](LICENSE) file.

## Acknowledgments

- IBM Quantum for hardware access
- The Ramanujan-LCFT correspondence discovered by IISc researchers (2025)

## Contact

Takayuki Takagi (高木 高正)  
Independent Researcher  
Higashimatsuyama, Saitama, Japan
