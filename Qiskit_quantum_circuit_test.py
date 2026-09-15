#%%
import numpy as np
from qiskit_experiments.library import StandardRB, InterleavedRB
from qiskit_experiments.framework import ParallelExperiment, BatchExperiment
import qiskit.circuit.library as circuits
from qiskit import transpile
seed = 1010


exp= StandardRB(physical_qubits=(0,1), lengths=[3], num_samples=1, seed=seed)
c = exp.circuits()[0]
c_raw= transpile(c)
c_raw.draw(output="mpl", style="iqp", idle_wires=False)
circuit= transpile(c, basis_gates=['rx','ry','id','cz']) #'iswap'
circuit.draw(output="mpl", style="iqp", idle_wires=False)