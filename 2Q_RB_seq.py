#%%
import numpy as np
from qiskit_experiments.library import StandardRB, InterleavedRB
from qiskit_experiments.framework import ParallelExperiment, BatchExperiment
import qiskit.circuit.library as circuits
from qiskit import transpile
seed = 1010
#%% Two qubit RB under CZ gate base

def Two_qubit_RB_seq(method:str='Standard',
                    gate_num:int=10,
                    gate_num_interval:int=5,
                    interleaved_element:str='X_pi_2',
                    num_samples:int=5):
    
    gate_run= np.arange(0,gate_num+1,gate_num_interval)[1:]
    RB_circuit=[]
    Circuit_plot={}
    Circuit_plot['raw']=[]
    Circuit_plot['Clifford']=[]
    if method=='Standard':
        for k in range(len(gate_run)):
            RB_meta2=[]
            plot_raw,plot_C=[],[]
            exp= StandardRB(physical_qubits=(0,1), lengths=[gate_run[k]], num_samples=num_samples, seed=seed)
            for j in range(num_samples):
                RB_meta1=[]
                c = exp.circuits()[j]
                c_raw= transpile(c)
                c_raw.draw(output="mpl", style="iqp", idle_wires=False)
                circuit= transpile(c, basis_gates=['rx','ry','id','cz'],optimization_level=0)
                circuit.draw(output="mpl", style="iqp", idle_wires=False)
                plot_raw.append(c_raw)
                plot_C.append(circuit)
                circuit_name_out= []  
                circuit_params_out= []  
                circuit_qubit_index_out=[]
                for i in range(len(circuit.data)):
                    c_n= circuit.data[i].operation._name
                    c_p= circuit.data[i].operation._params
                    c_idx= circuit.data[i].qubits[0]._index

                    if c_n == 'barrier' or c_n== 'measure':
                        pass
                    else:
                        circuit_name_out.append(c_n)
                        circuit_params_out.append(c_p)
                        circuit_qubit_index_out.append(c_idx)

                for i in range(len(circuit_name_out)):
                    gate=circuit_name_out[i]
                    target_qubit=circuit_qubit_index_out[i]
                    if gate!='cz':
                        angle= circuit_params_out[i][0]
                        if np.abs(angle) > 1.6 and angle>0:
                            r='pi'
                        elif np.abs(angle) > 1.6 and angle<0:
                            r='-pi'
                        elif np.abs(angle) < 1.6 and angle>0:
                            r='pi_2'
                        elif np.abs(angle) < 1.6 and angle<0:
                            r='-pi_2'

                        if gate== 'rx':
                            g='X'
                        elif gate== 'ry':
                            g='Y'  
                        RB_meta1.append(dict(gate_name= g+'_'+r,target_qubit=target_qubit))
                    else:
                        g='CZ'
                        RB_meta1.append(dict(gate_name= g,target_qubit=None))
                RB_meta2.append(RB_meta1) 
                Circuit_plot['raw'].append(plot_raw)
                Circuit_plot['Clifford'].append(plot_C) 
                
            RB_circuit.append(RB_meta2)
            
    elif method=='Interleaved':
        if interleaved_element=='X_pi_2':
            insert_gate= circuits.RXGate(np.pi/2)
        elif interleaved_element=='X_pi':
            insert_gate= circuits.RXGate(np.pi)
        elif interleaved_element=='X_-pi_2':
            insert_gate= circuits.RXGate(-np.pi/2)
        elif interleaved_element=='X_-pi':
            insert_gate= circuits.RXGate(-np.pi)
        elif interleaved_element=='Y_pi_2':
            insert_gate= circuits.RYGate(np.pi/2)
        elif interleaved_element=='Y_pi':
            insert_gate= circuits.RYGate(np.pi)
        elif interleaved_element=='Y_-pi_2':
            insert_gate= circuits.RYGate(-np.pi/2)
        elif interleaved_element=='Y_-pi':
            insert_gate= circuits.RYGate(-np.pi)
        else:
            raise TypeError ('Given interleaved_element is not existed')  
            
        for k in range(len(gate_run)):
            RB_meta2=[]
            plot_raw,plot_C=[],[]
            exp= InterleavedRB(interleaved_element=insert_gate, physical_qubits=(0,), lengths=[gate_run[k]], num_samples=num_samples, seed=seed,circuit_order="RIRIRI")
            for j in range(num_samples):
                RB_meta1=[]
                c = exp.circuits()[2*j+1]
                c_raw= transpile(c)
                #c_raw.draw(output="mpl", style="iqp", idle_wires=False)
                circuit= transpile(c, basis_gates=['rx','ry','id'],optimization_level=0)
                #circuit.draw(output="mpl", style="iqp", idle_wires=False)
                plot_raw.append(c_raw)
                plot_C.append(circuit)
                circuit_name= []  
                circuit_params= []
                circuit_name_out= []  
                circuit_params_out= []
                
                for i in range(len(circuit.data)):

                    c_n= circuit.data[i].operation._name
                    c_p= circuit.data[i].operation._params
                    circuit_name.append(c_n)
                    circuit_params.append(c_p)
                    
                    if c_n == 'barrier' or c_n== 'measure':
                        pass
                    else:
                        circuit_name_out.append(c_n)
                        circuit_params_out.append(c_p)
                        

                for i in range(len(circuit_name_out)):
                    gate=circuit_name_out[i]
                    angle= circuit_params_out[i][0]
                    
                    if np.abs(angle) > 1.6 and angle>0:
                        r='pi'
                    elif np.abs(angle) > 1.6 and angle<0:
                        r='-pi'
                    elif np.abs(angle) < 1.6 and angle>0:
                        r='pi_2'
                    elif np.abs(angle) < 1.6 and angle<0:
                        r='-pi_2'

                    if gate== 'rx':
                        g='X'
                    elif gate== 'ry':
                        g='Y'
                    RB_meta1.append(g+'_'+r)
                RB_meta2.append(RB_meta1) 
                Circuit_plot['raw'].append(plot_raw)
                Circuit_plot['Clifford'].append(plot_C) 
                
            RB_circuit.append(RB_meta2)
                
        
    return  dict(RB_circuit=RB_circuit,Circuit_plot=Circuit_plot)         
                
                
# Result= Two_qubit_RB_seq(method='Standard', #'Standard' 'Interleaved'
#                             gate_num=4,
#                             gate_num_interval=2,
#                             interleaved_element='X_pi_2',
#                             num_samples=1) 



