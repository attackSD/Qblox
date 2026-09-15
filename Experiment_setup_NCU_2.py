#%% Libraries import -------------------------------------------------------------------------------------------------------------------------
import sys
sys.path.append("/Users/USER/Desktop/Qblox") 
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

cluster = Cluster(name = "cluster0", identifier = ip.get(dev_id))

print(cluster)

# Reset the cluster
cluster.reset()        
print(cluster.get_system_state())

#%%  Hardware configuration -------------------------------------------------------------------------------------------------------------------------

hardware_cfg = {
    "config_type": "quantify_scheduler.backends.qblox_backend.QbloxHardwareCompilationConfig",
    "hardware_description": {
       "cluster0": {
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
            "q2:mw-q2.01": 0,
            "q3:mw-q3.01": 0,
            "q2:mw-q2.12": 0,
            "q3:mw-q3.12": 0,
            "q2:res-q2.ro": 0,
            "q3:res-q3.ro": 0
        },
        "mixer_corrections": {
            "q2:mw-q2.01": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            "q3:mw-q3.01": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            "q2:mw-q2.12": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            "q3:mw-q3.12": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            "q2:res-q2.ro": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            },
            "q3:res-q3.ro": {
                "auto_lo_cal": "on_lo_interm_freq_change",
                "auto_sideband_cal": "on_interm_freq_change",
                # "dc_offset_i": 0.0,
                # "dc_offset_q": 0.0,
                # "amp_ratio": 1.0,
                # "phase_error": 0.0
            }
        },
        "modulation_frequencies": {
            "q2:mw-q2.01": {
                "lo_freq": 4e9
            },
            "q3:mw-q3.01": {
                "lo_freq": 4e9
            },
            "q2:mw-q2.12": {
                "lo_freq": 4e9
            },
            "q3:mw-q3.12": {
                "lo_freq": 4e9
            },
            "q2:res-q2.ro": {
                "lo_freq": 6.1e9
            },
            "q3:res-q3.ro": {
                "lo_freq": 6.2e9
            },
            "q2:res-q2.extral": {
                "lo_freq": 6.1e9
            },
            "q3:res-q3.extral": {
                "lo_freq": 6.2e9
            },
        }
    },
    "connectivity": {
        "graph": [
            [
                "cluster0.module4.complex_output_0",
                "q2:mw"
            ],
            [
                "cluster0.module4.complex_output_1",
                "q3:mw"
            ],
            [
                "cluster0.module2.real_output_0",
                "q2:fl"
            ],
            [
                "cluster0.module2.real_output_1",
                "q3:fl"
            ],
            [
                "cluster0.module6.complex_output_0",
                "q2:res"
            ],
            [
                "cluster0.module6.complex_output_0",
                "q3:res"
            ],
        ]
    }
}
    
#%%  Quantum device setting -------------------------------------------------------------------------------------------------------------------------

meas_device= dict(qubit=['q2','q3'],coupler=[])

quantum_device = create_quantum_device(hardware_cfg, qubits=meas_device['qubit'])


meas_ctrl, instrument_coordinator = configure_measurement_control_loop(quantum_device, cluster)

# Flux bias setting
flux_settable_map:callable = {
            "q2":cluster.module2.out0_offset,
            "q3":cluster.module2.out1_offset,
        }

# default the offset in circuit
for i in flux_settable_map:
    flux_settable_map[i](0.00)

# Activate NCO delay compensation
for i in range(6):
    getattr(cluster.module6, f"sequencer{i}").nco_prop_delay_comp_en(True)
    getattr(cluster.module6, f"sequencer{i}").nco_prop_delay_comp(50)


#%%  Parameters initial configuration -------------------------------------------------------------------------------------------------------------------------

    
para = {
"XY_gate": {
    "f01_guess": {
        "q0": 4*1e9,
        "q1": 4*1e9,
        "q2": 2.643*1e9,
        "q3": 3.835*1e9,
        "q4": 4*1e9,
    },
    "f01": {
        "q0": 4*1e9,
        "q1": 4*1e9,
        "q2": 4*1e9,
        "q3": 4*1e9,
        "q4": 4*1e9,
    },
    "f12": {
        "q0": 4*1e9,
        "q1": 4*1e9,
        "q2": 4*1e9,
        "q3": 4*1e9,
        "q4": 4*1e9,
    },
    "pi_2_01_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "pi_01_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "pi_01_Du": {
        "q0": 40*1e-9,
        "q1": 40*1e-9,
        "q2": 40*1e-9,
        "q3": 40*1e-9,
        "q4": 40*1e-9,
    },
    "pi_12_amp": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "pi_12_Du": {
        "q0": 40*1e-9,
        "q1": 40*1e-9,
        "q2": 40*1e-9,
        "q3": 40*1e-9,
        "q4": 40*1e-9,
    },
    "XY_Delay": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "IF": {
        "q0": 300*1e6,
        "q1": 300*1e6,
        "q2": 300*1e6,
        "q3": 300*1e6,
        "q4": 300*1e6,
    },
    "output_att": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    
},

"Zq_gate": {
    "Zq": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "Zq_delay": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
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
        "q0": 4.5247*1e9,
        "q1": 4.6211*1e9,
        "q2": 4.7124*1e9,
        "q3": 4.8076*1e9,
        "q4": 6*1e9,
    },
    "f_bare": {
        "q0": 0,
        "q1": 0,
        "q2": 0,
        "q3": 0,
        "q4": 0,
    },
    "R_F": {
        "q0": 5.95*1e9,
        "q1": 6.05*1e9,
        "q2": 5.9*1e9,
        "q3": 6.1*1e9,
        "q4": 6*1e9,
    },
    "R_amp": {
        "q0": 0.2,
        "q1": 0.2,
        "q2": 0.2,
        "q3": 0.2,
        "q4": 0.2,
    },
    "R_duration": {
        "q0": 5e-6,
        "q1": 5e-6,
        "q2": 15e-6,
        "q3": 5e-6,
        "q4": 5e-6,
    },
    "R_integration": {
        "q0": 5e-6,
        "q1": 5e-6,
        "q2": 5e-6,
        "q3": 5e-6,
        "q4": 5e-6,
    },
    "R_inte_delay":{
        "q0": 204e-9,
        "q1": 204e-9,
        "q2": 204e-9,
        "q3": 204e-9,
        "q4": 204e-9,
    },
    "LO": {
        "q0": 6.1*1e9,
        "q1": 6.1*1e9,
        "q2": 4.6*1e9,
        "q3": 4.6*1e9,
        "q4": 6.1*1e9,
    },
    "output_att": {
        "q0": 40,
        "q1": 40,
        "q2": 40,
        "q3": 40,
        "q4": 40,
    },
},
"Reset_time":1500e-6,

"Acquisition": {
    "IQ_g": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
    },
    "IQ_e": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
    },
    "IQ_f": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
    },
    "IQ_d": {
        "q0": [0,0],
        "q1": [0,0],
        "q2": [0,0],
        "q3": [0,0],
        "q4": [0,0],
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
    },
    'Standard_RB_1Q':{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
    },
    'Standard_RB_2Q':{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
    },
},
"Zq_gate": {
    "Cryoscope": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
    },
    "Z_vs_f01_conversion":{
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
    },
},
"Readout": {
    "f_eff_bare": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
    },
    "ac_Stark": {
        "q0": None,
        "q1": None,
        "q2": None,
        "q3": None,
        "q4": None,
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
                    "q4": 0,},
        'Max_delta_f01': 
                    {"q0": 0,
                     "q1": 0,
                     "q2": 0,
                     "q3": 0,
                     "q4": 0,},
        'Charge_degeneracy_Vg': 
                    {"q0": 0,
                     "q1": 0,
                     "q2": 0,
                     "q3": 0,
                     "q4": 0,},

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
Anal_config= Analysis_parameters(Analysis_data)


Save_graph_path= "D:/QC_data/NCU_202504_Ke_round2/"
Database_file_path= 'NCU_202504_Ke_round2'
paths=dict(Save_graph_path=Save_graph_path,Database_file_path=Database_file_path)

n_s=2 # number of schedule in pulse_preview




# %%
