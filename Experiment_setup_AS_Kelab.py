#%% Libraries import -------------------------------------------------------------------------------------------------------------------------
import sys
sys.path.append("/Users/Shared/Qblox_v4")
import os 
from Hardware_setting import*
from Parameter_Space import*
from Measurement_Master import*
from Save import*
from tqdm import tqdm
from quantify_scheduler.backends.graph_compilation import SerialCompiler

#%%  Instrument connection -------------------------------------------------------------------------------------------------------------------------
meas_datadir = '.data'
dh.set_datadir(meas_datadir)
# Connect to Cluster
warnings.simplefilter("ignore")
connect, ip = connect_clusters()
Instrument.close_all()              # Close all existing QCoDeS Instrument instances
dev_id = connect.value   

cluster = Cluster(name = "drke",identifier = '192.168.50.242')
print(cluster)
# Reset the cluster
cluster.reset()        

meas_device= dict(qubit=['q0','q2'],coupler=[]) 
q_list= (meas_device['qubit']+meas_device['coupler'])
Q1= set_name(meas_device['qubit'][0])  
Q2= set_name(meas_device['qubit'][1])  
Q1_Z_port= 0 # Z port labels from 0,1,2,3 for QCM
Q2_Z_port= 1

#%%  Hardware configuration -------------------------------------------------------------------------------------------------------------------------

hardware_cfg = {
    "config_type": "quantify_scheduler.backends.qblox_backend.QbloxHardwareCompilationConfig",
    "hardware_description": {
       cluster.name: {
            "instrument_type": "Cluster",
            "modules": {
                "2": {
                    "instrument_type": "QCM"
                },
                "4": {
                    "instrument_type": "QCM_RF"
                },
                "6": {
                    "instrument_type": "QRM_RF"
                }
            },
            "sequence_to_file": False,
            "ref": "internal"
        }
    },
    "hardware_options": {
        "output_att": {
            Q1['xy_01']: 0,
            Q2['xy_01']: 0,
            Q1['xy_12']: 0,
            Q2['xy_12']: 0,
            Q1['ro']: 0,
            Q2['ro']: 0,
        },
        "mixer_corrections": {
            Q1['xy_01']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            Q2['xy_01']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            Q1['xy_12']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            Q2['xy_12']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            Q1['ro']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            Q2['ro']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
        },
        "modulation_frequencies": {
            Q1['xy_01']: {
                "lo_freq": 4e9
            },
            Q2['xy_01']: {
                "lo_freq": 4e9
            },
            Q1['xy_12']: {
                "lo_freq": 4e9
            },
            Q2['xy_12']: {
                "lo_freq": 4e9
            },
            Q1['ro']: {
                "lo_freq": 6.1e9
            },
            Q2['ro']: {
                "lo_freq": 6.2e9
            },
            Q1['ro_ex']: {
                "lo_freq": 6.1e9
            },
            Q2['ro_ex']: {
                "lo_freq": 6.2e9
            },
        }
    },
    "connectivity": {
        "graph": [
            [
                cluster.name+".module4.complex_output_0",
                Q1['xy_port']  
            ],
            [
                cluster.name+".module4.complex_output_1",
                Q2['xy_port']  
            ],
            [
                cluster.name+".module2.real_output_"+str(Q1_Z_port),
                Q1['z_port']
            ],
            [
                cluster.name+".module2.real_output_"+str(Q2_Z_port),
                Q2['z_port']
            ],
            [
                cluster.name+".module6.complex_output_0",
                Q1['ro_port']
            ],
                        [
                cluster.name+".module6.complex_output_0",
                Q2['ro_port']
            ],
        ]
    }
}

#%%  Quantum device setting -------------------------------------------------------------------------------------------------------------------------

quantum_device = create_quantum_device(hardware_cfg, qubits=meas_device['qubit'])


meas_ctrl, instrument_coordinator = configure_measurement_control_loop(quantum_device, cluster)

# Flux bias setting
flux_settable_map:callable = {
            Q1['name']:getattr(cluster.module2, f'out{str(Q1_Z_port)}_offset'),
            Q2['name']:getattr(cluster.module2, f'out{str(Q2_Z_port)}_offset'),
                             }

# default the offset in circuit
for i in flux_settable_map:
    flux_settable_map[i](0.00)

# Activate NCO delay compensation (QRM-RF)
for i in range(6):
    getattr(cluster.module6, f"sequencer{i}").nco_prop_delay_comp_en(True)
    getattr(cluster.module6, f"sequencer{i}").nco_prop_delay_comp(50)



#%%  Parameters initial configuration -------------------------------------------------------------------------------------------------------------------------

    
para = {
"XY_gate": {
    "f01_guess": { 
        "q0": 3.06742*1e9,
        "q1": 3.9307*1e9,
        "q2": 2.644*1e9,
        "q3": 3.733*1e9,
        "q4": 4.768*1e9,
        "q5": 2.74*1e9,
    },
    "f01": {
        "q0": 4.728*1e9,
        "q1": 4.165*1e9,
        "q2": 4*1e9,
        "q3": 4*1e9,
        "q4": 4*1e9,
        "q5": 4*1e9,
    },
    "f12": {
        "q0": 4*1e9,
        "q1": 4*1e9,
        "q2": 4*1e9,
        "q3": 4*1e9,
        "q4": 4*1e9,
        "q5": 4*1e9,
    },
    "pi_2_01_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "pi_01_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "pi_01_Du": {
        "q0": 40*1e-9,
        "q1": 40*1e-9,
        "q2": 40*1e-9,
        "q3": 40*1e-9,
        "q4": 40*1e-9,
        "q5": 40*1e-9,
    },
    "pi_12_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "pi_12_Du": {
        "q0": 40*1e-9,
        "q1": 40*1e-9,
        "q2": 40*1e-9,
        "q3": 40*1e-9,
        "q4": 40*1e-9,
        "q5": 40*1e-9,
    },
    "XY_Delay": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "IF": {
        "q0": 300*1e6,
        "q1": 300*1e6,
        "q2": 300*1e6,
        "q3": 300*1e6,
        "q4": 300*1e6,
        "q5": 300*1e6,
    },
    "output_att": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    
},

"Zq_gate": {
    "Zq": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "Zq_delay": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
},

"Zc_gate": {
    "Zc": {
        "qc0": 0,
        "qc1": 0,
        "qc2": 0,
        "qc3": 0,
    },
    "Zc_delay": {
        "qc0": 0,
        "qc1": 0,
        "qc2": 0,
        "qc3": 0,
    },
},

"Readout": {
    "f_bare_guess": {
        "q0": 4.5242*1e9,
        "q1": 4.6195*1e9,
        "q2": 4.7124*1e9,
        "q3": 4.8067*1e9,
        "q4": 6.0161*1e9,
        "q5": 5.64*1e9,
    },
    "f_bare": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
        "q5": 0,
    },
    "R_F": {
        "q0": 5.95*1e9,
        "q1": 6.05*1e9,
        "q2": 5.9*1e9,
        "q3": 6.1*1e9,
        "q4": 6*1e9,
        "q5": 6*1e9,

    },
    "R_amp": {
        "q0": 0.2,
        "q1": 0.2,
        "q2": 0.2,
        "q3": 0.2,
        "q4": 0.2,
        "q5": 0.2,
    },
    "R_duration": {
        "q0": 5e-6,
        "q1": 5e-6,
        "q2": 5e-6,
        "q3": 5e-6,
        "q4": 5e-6,
        "q5": 5e-6,
    },
    "R_integration": {
        "q0": 5e-6,
        "q1": 5e-6,
        "q2": 5e-6,
        "q3": 5e-6,
        "q4": 5e-6,
        "q5": 5e-6,
    },
    "R_inte_delay":{
        "q0": 240e-9,
        "q1": 240e-9,
        "q2": 240e-9,
        "q3": 240e-9,
        "q4": 240e-9,
        "q5": 240e-9,
    },
    "LO": {
        "q0": 4.7*1e9,
        "q1": 4.7*1e9,
        "q2": 4.7*1e9,
        "q3": 4.7*1e9,
        "q4": 4.7*1e9,
        "q5": 4.7*1e9,
    },
    "output_att": {
        "q0": 54,
        "q1": 54,
        "q2": 54,
        "q3": 54,
        "q4": 54,
        "q5": 54,
    },
},
"Reset_time":150e-6,

"Acquisition": {
    "IQ_g": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
        "q5": [0,0],
    },
    "IQ_e": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
        "q5": [0,0],
    },
    "IQ_f": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
        "q5": [0,0],
    },
    "IQ_d": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
        "q5": [0,0],
    },
}
}



Analysis_data={
'XY_gate':{
    'DRAG':{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
    'Standard_RB_1Q':{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
    'Standard_RB_2Q':{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
},
"Zq_gate": {
    "Cryoscope": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
    "Z_vs_f01_conversion":{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
},
"Readout": {
    "f_eff_bare": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
    "ac_Stark": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
        "q5": None,
    },
},
"Two_qubit_gate":{
    "iSWAP": {
        "q0q1": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q1q2": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q2q3": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q3q4": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
    },
    "sqrt_iSWAP": {
        "q0q1": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q1q2": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q2q3": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q3q4": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
    },
    "CZ_pi": {
        "q0q1": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q1q2": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q2q3": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
        "q3q4": {'Zq1':0,
                 'Zq2':0,
                 'Zc':0,
                 'ts':100*1e-9},
    },
},
'Charge_parity':{
        'f01_bar': {"q0": 0,
                    "q1": 0,
                    "q2": 0,
                    "q3": 0,
                    "q4": 0,
                    "q5": 0,},
        'Max_delta_f01': 
                    {"q0": 0,
                     "q1": 0,
                     "q2": 0,
                     "q3": 0,
                     "q4": 0,
                     "q5": 0,},
        'Charge_degeneracy_Vg': 
                    {"q0": 0,
                     "q1": 0,
                     "q2": 0,
                     "q3": 0,
                     "q4": 0,
                     "q5": 0,},
},
'Flux_crosstalk':{"matrix":pd.DataFrame(np.identity(len(q_list)), index=q_list, columns=q_list) 
}
}


"""
   Exper_config.get......
   Anal_config.get......
    ===> check "Experiment_parameters"/Analysis_parameters information in the console
    
   UpdateXXX.XXX(Exper_config,*args)
   ===> update "Experiment_parameters" information in the console 
   
   UpdateXXX_analysis.XXX(Anal_config,*args)
   ===> update "Analysis_parameters" information in the console 
    
"""

Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data,meas_device)

Save_graph_path= "/Users/Shared/Data_graph/FQV1_alpha_Ta_20251004/"
Database_file_path= 'FQV1_alpha_Ta_20251004'
os.makedirs(Save_graph_path,exist_ok=True)
paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)


n_s=2# number of schedule in pulse_preview


# %%
