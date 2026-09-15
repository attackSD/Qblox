#%% Libraries import -------------------------------------------------------------------------------------------------------------------------
import sys
sys.path.append("/Users/admin/Desktop/Qblox")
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

cluster = Cluster(name = "cluster-mm",identifier = '10.21.19.201',port=5010)
print(cluster)
# Reset the cluster
cluster.reset()        


meas_device= dict(qubit=['q0','q1','q2'],coupler=['qc0','qc1']) 
q_list= (meas_device['qubit']+meas_device['coupler'])
Q1= set_name(meas_device['qubit'][0])  
Q2= set_name(meas_device['qubit'][1]) 
Q3= set_name(meas_device['qubit'][2])  
Qc1= set_name(meas_device['coupler'][0])
Qc2= set_name(meas_device['coupler'][1])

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
                    "instrument_type": "QCM"
                },
                "8": {
                    "instrument_type": "QCM_RF"
                },
                "10": {
                    "instrument_type": "QCM_RF"
                },
                "20": {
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
            Q3['xy_01']: 0,
            Q1['xy_12']: 0,
            Q2['xy_12']: 0,
            Q3['xy_12']: 0,
            Q1['ro']: 0,
            Q2['ro']: 0,
            Q3['ro']: 0,
        },
        "mixer_corrections": {
            Q1['xy_01']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q2['xy_01']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q3['xy_01']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q1['xy_12']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q2['xy_12']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q3['xy_12']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q1['ro']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q2['ro']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
            Q3['ro']: {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
            },
        },
        "modulation_frequencies": {
            Q1['xy_01']: {
                "lo_freq": 4e9
            },
            Q2['xy_01']: {
                "lo_freq": 4e9
            },
            Q3['xy_01']: {
                "lo_freq": 4e9
            },
            Q1['xy_12']: {
                "lo_freq": 4e9
            },
            Q2['xy_12']: {
                "lo_freq": 4e9
            },
            Q3['xy_12']: {
                "lo_freq": 4e9
            },
            Q1['ro']: {
                "lo_freq": 6.1e9
            },
            Q2['ro']: {
                "lo_freq": 6.1e9
            },
            Q3['ro']: {
                "lo_freq": 6.1e9
            },
            Q1['ro_ex']: {
                "lo_freq": 6.1e9
            },
            Q2['ro_ex']: {
                "lo_freq": 6.1e9
            },
            Q3['ro_ex']: {
                "lo_freq": 6.1e9
            },
        }
    },
    "connectivity": {
        "graph": [
            [
                cluster.name+".module8.complex_output_0",
                Q1['xy_port']  
            ],
            [
                cluster.name+".module8.complex_output_1",
                Q2['xy_port']  
            ],
            [
                cluster.name+".module10.complex_output_0",
                Q3['xy_port']  
            ],
            [
                cluster.name+".module2.real_output_0",
                Q1['z_port']
            ],
            [
                cluster.name+".module2.real_output_1",
                Q2['z_port']
            ],
            [
                cluster.name+".module2.real_output_2",
                Q3['z_port']
            ],
            [
                cluster.name+".module4.real_output_0",
                Qc1['z_port']
            ],
            [
                cluster.name+".module4.real_output_1",
                Qc2['z_port']
            ],
            [
                cluster.name+".module20.complex_output_0",
                Q1['ro_port']
            ],
            [
                cluster.name+".module20.complex_output_0",
                Q2['ro_port']
            ],
            [
                cluster.name+".module20.complex_output_0",
                Q3['ro_port']
            ],
        ]
    }
}

#%%  Quantum device setting -------------------------------------------------------------------------------------------------------------------------

quantum_device = create_quantum_device(hardware_cfg, qubits=meas_device['qubit'])


meas_ctrl, instrument_coordinator = configure_measurement_control_loop(quantum_device, cluster)

# Flux bias setting
flux_settable_map:callable = {
            Q1['name']:cluster.module2.out0_offset,
            Q2['name']:cluster.module2.out1_offset,
            Q3['name']:cluster.module2.out2_offset,
            Qc1['name']:cluster.module4.out0_offset,
            Qc2['name']:cluster.module4.out1_offset,
                             }

# default the offset in circuit
for i in flux_settable_map:
    flux_settable_map[i](0.00)

# Activate NCO delay compensation (QRM-RF)
for i in range(6):
    getattr(cluster.module20, f"sequencer{i}").nco_prop_delay_comp_en(True)
    getattr(cluster.module20, f"sequencer{i}").nco_prop_delay_comp(50)




#%%  Parameters initial configuration -------------------------------------------------------------------------------------------------------------------------

    
para = {
"XY_gate": {
    "f01_guess": { 
        "q0": 4.728*1e9,
        "q1": 4.165*1e9,
        "q2": 2.955*1e9,
        "q3": 3.355*1e9,
        "q4": 3.05*1e9,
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
        "q0": 10,
        "q1": 10,
        "q2": 10,
        "q3": 10,
        "q4": 10,
        "q5": 10,
    },
    "pulse_type":{
        "q0": "Gaussian", #choice: Gaussian, DRAG
        "q1": "Gaussian",
        "q2": "Gaussian",
        "q3": "Gaussian",
        "q4": "Gaussian",
        "q5": "Gaussian",   
    },
    "pulse_shape_info":{
        "q0": {}, 
        "q1": {},
        "q2": {},
        "q3": {},
        "q4": {},
        "q5": {},   
    }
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
        "q0": 5.997*1e9,
        "q1": 6.0758*1e9,
        "q2": 5.927*1e9,
        "q3": 5.113*1e9,
        "q4": 5.46*1e9,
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
        "q0": 6.1*1e9,
        "q1": 6.1*1e9,
        "q2": 6.1*1e9,
        "q3": 6.1*1e9,
        "q4": 6.1*1e9,
        "q5": 6.1*1e9,
    },
    "output_att": {
        "q0": 50,
        "q1": 50,
        "q2": 50,
        "q3": 50,
        "q4": 50,
        "q5": 50,
    },
    "pulse_type":{
        "q0": "Square", #choice: Square, DRACHMA, Gaussian, Square
        "q1": "Square",
        "q2": "Square",
        "q3": "Square",
        "q4": "Square",
        "q5": "Square",   
    },
    "pulse_shape_info":{
        "q0": {}, 
        "q1": {},
        "q2": {},
        "q3": {},
        "q4": {},
        "q5": {},   
    }
},
"Reset_time":200e-6,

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

Save_graph_path= "/Users/admin/Desktop/Measured_data/5Q4C_1119/"
Database_file_path= '5Q4C_1119'
os.makedirs(Save_graph_path,exist_ok=True)
paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)


n_s=2# number of schedule in pulse_preview



# %%
