"""
Ramanujan-LCFT-FSIG Triangle Correspondence Experiment
=======================================================

This module implements GHZ state experiments to test whether quantum
decoherence follows the elliptic integral structure predicted by
Ramanujan's modular forms.

Author: Takayuki Takagi
License: MIT
"""

from qiskit import QuantumCircuit, transpile
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
import numpy as np
from typing import List, Dict, Optional
from dataclasses import dataclass
import json
from datetime import datetime


@dataclass
class GHZResult:
    """Results from a single GHZ experiment run."""
    delay_dt: int
    fidelity: float
    mermin_value: float
    x_param: float  # Decoherence parameter: 1 - F
    lambda3: float  # Structural constant
    counts_zzz: Dict[str, int]
    correlators: Dict[str, float]


def create_ghz_circuit(n_qubits: int = 3, delay_dt: int = 0) -> QuantumCircuit:
    """
    Create a GHZ state circuit with optional delay for decoherence control.
    
    Parameters
    ----------
    n_qubits : int
        Number of qubits (default: 3)
    delay_dt : int
        Delay duration in dt units (backend-dependent)
    
    Returns
    -------
    QuantumCircuit
        GHZ preparation circuit with measurement in Z basis
    """
    qc = QuantumCircuit(n_qubits, n_qubits)
    
    # Create GHZ state: |GHZ⟩ = (|000⟩ + |111⟩) / √2
    qc.h(0)
    for i in range(n_qubits - 1):
        qc.cx(i, i + 1)
    
    # Insert delay for controlled decoherence (T1/T2 decay)
    if delay_dt > 0:
        qc.barrier()
        qc.delay(delay_dt, range(n_qubits), unit='dt')
        qc.barrier()
    
    # Measure in Z basis
    qc.measure(range(n_qubits), range(n_qubits))
    
    return qc


def create_mermin_circuits(n_qubits: int = 3, delay_dt: int = 0) -> List[QuantumCircuit]:
    """
    Create circuits for Mermin inequality measurement.
    
    For 3 qubits, measures in bases: ZZZ, XYY, YXY, YYX, XXX
    
    Parameters
    ----------
    n_qubits : int
        Number of qubits (default: 3)
    delay_dt : int
        Delay duration in dt units
    
    Returns
    -------
    List[QuantumCircuit]
        List of 5 circuits for Mermin measurement
    """
    # Measurement bases for 3-qubit Mermin inequality
    bases = [
        ['Z', 'Z', 'Z'],  # Circuit 0: Fidelity check
        ['X', 'Y', 'Y'],  # Circuit 1: Mermin term 1
        ['Y', 'X', 'Y'],  # Circuit 2: Mermin term 2
        ['Y', 'Y', 'X'],  # Circuit 3: Mermin term 3
        ['X', 'X', 'X'],  # Circuit 4: Mermin term 4
    ]
    
    circuits = []
    
    for basis in bases:
        qc = QuantumCircuit(n_qubits, n_qubits)
        
        # Create GHZ state
        qc.h(0)
        for i in range(n_qubits - 1):
            qc.cx(i, i + 1)
        
        # Insert delay
        if delay_dt > 0:
            qc.barrier()
            qc.delay(delay_dt, range(n_qubits), unit='dt')
            qc.barrier()
        
        # Apply basis rotations
        qc.barrier()
        for i, b in enumerate(basis):
            if b == 'X':
                qc.h(i)  # Z → X basis
            elif b == 'Y':
                qc.sdg(i)  # S†
                qc.h(i)    # Z → Y basis
            # Z needs no rotation
        
        qc.measure(range(n_qubits), range(n_qubits))
        circuits.append(qc)
    
    return circuits


def calculate_correlator(counts: Dict[str, int]) -> float:
    """
    Calculate expectation value ⟨O₁O₂O₃⟩ from measurement counts.
    
    Parameters
    ----------
    counts : Dict[str, int]
        Measurement counts from Qiskit
    
    Returns
    -------
    float
        Expectation value in [-1, 1]
    """
    total = sum(counts.values())
    expectation = 0.0
    
    for bitstring, count in counts.items():
        # Count number of 1s (parity)
        parity = bitstring.count('1') % 2
        sign = 1 if parity == 0 else -1
        expectation += sign * count
    
    return expectation / total


def calculate_fidelity(counts: Dict[str, int]) -> float:
    """
    Calculate GHZ state fidelity from ZZZ measurement.
    
    Fidelity F = P(|000⟩) + P(|111⟩)
    
    Parameters
    ----------
    counts : Dict[str, int]
        Measurement counts in Z basis
    
    Returns
    -------
    float
        Fidelity in [0, 1]
    """
    total = sum(counts.values())
    p_000 = counts.get('000', 0) / total
    p_111 = counts.get('111', 0) / total
    return p_000 + p_111


def calculate_lambda3(x: float) -> float:
    """
    Calculate theoretical structural constant λ₃(x).
    
    λ₃(x) = 3 / (8 K(√x)²)
    
    where K is the complete elliptic integral of the first kind.
    
    Parameters
    ----------
    x : float
        Decoherence parameter (1 - F)
    
    Returns
    -------
    float
        Structural constant
    """
    from scipy.special import ellipk
    
    if x < 0 or x >= 1:
        return np.nan
    
    K = ellipk(x)  # K(m) where m = k²
    return 3 / (8 * K**2)


def run_decoherence_scan(
    backend_name: str = 'ibm_torino',
    delay_durations: Optional[List[int]] = None,
    shots: int = 30000,
    save_results: bool = True
) -> List[GHZResult]:
    """
    Run GHZ experiments with varying decoherence (delay).
    
    Parameters
    ----------
    backend_name : str
        IBM Quantum backend name
    delay_durations : List[int], optional
        List of delay durations in dt units
    shots : int
        Number of shots per circuit
    save_results : bool
        Whether to save results to JSON file
    
    Returns
    -------
    List[GHZResult]
        Results for each delay setting
    """
    if delay_durations is None:
        delay_durations = [0, 500, 1000, 2000, 4000, 8000, 16000]
    
    # Initialize IBM Quantum service
    service = QiskitRuntimeService()
    backend = service.backend(backend_name)
    
    print(f"Running on {backend_name}")
    print(f"Delay settings: {delay_durations}")
    print(f"Shots per circuit: {shots}")
    
    results = []
    
    for delay_dt in delay_durations:
        print(f"\n--- Delay: {delay_dt} dt ---")
        
        # Create circuits
        circuits = create_mermin_circuits(delay_dt=delay_dt)
        
        # Transpile
        transpiled = transpile(circuits, backend, optimization_level=1)
        
        # Run
        sampler = SamplerV2(backend)
        job = sampler.run(transpiled, shots=shots)
        print(f"Job ID: {job.job_id()}")
        
        # Get results
        result = job.result()
        
        # Extract counts for each circuit
        counts_list = []
        for i in range(5):
            pub_result = result[i]
            counts = pub_result.data.meas.get_counts()
            counts_list.append(counts)
        
        # Calculate metrics
        fidelity = calculate_fidelity(counts_list[0])
        x_param = 1 - fidelity
        
        correlators = {
            'ZZZ': calculate_correlator(counts_list[0]),
            'XYY': calculate_correlator(counts_list[1]),
            'YXY': calculate_correlator(counts_list[2]),
            'YYX': calculate_correlator(counts_list[3]),
            'XXX': calculate_correlator(counts_list[4]),
        }
        
        # Mermin inequality: M = ⟨XYY⟩ + ⟨YXY⟩ + ⟨YYX⟩ - ⟨XXX⟩
        mermin = (correlators['XYY'] + correlators['YXY'] + 
                  correlators['YYX'] - correlators['XXX'])
        
        lambda3 = calculate_lambda3(x_param)
        
        print(f"Fidelity: {fidelity:.4f}")
        print(f"x = 1-F: {x_param:.4f}")
        print(f"Mermin: {abs(mermin):.4f} / 4")
        print(f"λ₃(x): {lambda3:.6f}")
        
        results.append(GHZResult(
            delay_dt=delay_dt,
            fidelity=fidelity,
            mermin_value=mermin,
            x_param=x_param,
            lambda3=lambda3,
            counts_zzz=counts_list[0],
            correlators=correlators
        ))
    
    # Save results
    if save_results:
        save_path = f"data/results_{backend_name}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.json"
        save_experiment_results(results, save_path)
        print(f"\nResults saved to {save_path}")
    
    return results


def save_experiment_results(results: List[GHZResult], filepath: str):
    """Save experiment results to JSON file."""
    import os
    os.makedirs(os.path.dirname(filepath), exist_ok=True)
    
    data = {
        'timestamp': datetime.now().isoformat(),
        'results': [
            {
                'delay_dt': r.delay_dt,
                'fidelity': r.fidelity,
                'mermin_value': r.mermin_value,
                'x_param': r.x_param,
                'lambda3': r.lambda3,
                'counts_zzz': r.counts_zzz,
                'correlators': r.correlators
            }
            for r in results
        ]
    }
    
    with open(filepath, 'w') as f:
        json.dump(data, f, indent=2)


def load_experiment_results(filepath: str) -> List[GHZResult]:
    """Load experiment results from JSON file."""
    with open(filepath, 'r') as f:
        data = json.load(f)
    
    return [
        GHZResult(
            delay_dt=r['delay_dt'],
            fidelity=r['fidelity'],
            mermin_value=r['mermin_value'],
            x_param=r['x_param'],
            lambda3=r['lambda3'],
            counts_zzz=r['counts_zzz'],
            correlators=r['correlators']
        )
        for r in data['results']
    ]


# Constants
LAMBDA3_STAR = 3 / (2 * np.pi**2)  # ≈ 0.1520


if __name__ == '__main__':
    # Example: Run with minimal delay settings for testing
    print("Ramanujan-LCFT-FSIG Triangle Correspondence Experiment")
    print("=" * 60)
    print(f"Theoretical λ₃* = {LAMBDA3_STAR:.6f}")
    print()
    
    # For local testing without IBM Quantum:
    print("Testing theoretical calculations...")
    for x in [0.0, 0.05, 0.10, 0.20, 0.30]:
        l3 = calculate_lambda3(x)
        ratio = l3 / LAMBDA3_STAR if l3 else 0
        print(f"x = {x:.2f}: λ₃(x) = {l3:.6f} ({ratio*100:.1f}% of λ₃*)")
