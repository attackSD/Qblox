from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%% Multiplex_single_shot_2Q -------------------------------------------------------------------------------------------------------------------------

def Multiplex_single_shot_2Q(shots:int=1000,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True, meas_q:list=['q0'], Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = Multi_2Q_SS_sche  
    for q in meas_q:
        LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
        hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Readout_voltage_overflow_shielder(Exper_config,meas_q)
    Raw_data_collect = {}
    Save_data_collect= {}
    def state_dep_sched(ini_state):
        sched_kwargs = dict(q=meas_q,
                            ini_state=ini_state,
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
        
        if run:
            mission =  dict(title="Multiplex_single_shot_2Q",
                            meas_q=str(meas_q),
                            quantum_device_input=Exper_config.device,
                            meas_ctrl=meas_ctrl,
                            sweep_degree=None,
                            schedule_info=sched_kwargs,
                            schedule_func=sche_func,
                            first_sweep=None,
                            second_sweep=None,
                            first_samples=None,
                            second_samples=None,
                            single_shot=True,
                            n_avg_or_shots=shots,
                            real_imag=True,
                            times=1,
                            add_kwargs=dict(ini_state=ini_state,
                                            Active_reset=Active_reset,
                                            Active_reset_buffer_time=Active_reset_buffer_time,
                                            ),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=True,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            Raw_data_collect[str(ini_state)] = Raw_data
            Save_data_collect[str(ini_state)] = Save_data
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    start_time= datetime.now()
    save_time_info.update({"Exp_start_time":start_time})   
    state_dep_sched(['g','g'])
    state_dep_sched(['e','g'])
    state_dep_sched(['g','e'])
    state_dep_sched(['e','e'])
    Exper_config.get_All_info(meas_q[0])
    Exper_config.get_All_info(meas_q[1])
    end_time= datetime.now()
    save_time_info.update({"Exp_end_time":end_time})
    if run:
        Process_data=Data_processing().Qubit_state_single_shot_2Q(Raw_data_collect)
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect[str(['g','g'])].title
            id= Save_to_Mongo(Save_format(paths,meas_q[0]+meas_q[1],title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,meas_q[0]+meas_q[1],title,id,start_time,end_time)
        else: 
            id=None  
        return Raw_data_collect, Process_data, id
    return None,None,None



Raw_data_collect_2Qss, Process_data_2Qss, id_2Qss= Multiplex_single_shot_2Q(shots=10000,
                                                                            Active_reset=False,
                                                                            Active_reset_buffer_time=2*1e-6,
                                                                            run=True,
                                                                            meas_q=['q0','q1'],
                                                                            Save=True,
                                                                            Save_additional_args="PA_off",)



#%%   Plot data: Multiplex_single_shot_2Q -------------------------------------------------------------------------------------------------------------------------
Save_figure=True # Without save the data, you can't save the graph
meas_q= eval(Raw_data_collect_2Qss[str(['g','g'])].meas_q)
anal_info= dict(f01_2Q=[Exper_config.XY_data.f01[meas_q[0]],Exper_config.XY_data.f01[meas_q[1]]],
                tau_2Q= [Exper_config.Readout_data.R_integration[meas_q[0]],Exper_config.Readout_data.R_integration[meas_q[1]]],
                T1_2Q=[20*1e-6,20*1e-6])

result_2Qss= Analysis_engine().Multiplex_single_shot_2Q(Process_data_2Qss,anal_info)
Visualize().Multiplex_single_shot_2Q(Raw_data_collect_2Qss,Process_data_2Qss,result_2Qss,Save_figure,Save_graph_path,id_2Qss)


#%% Update 2Q (Ig,Qg) (Ie,Qe) here -------------------------------------------------------------------------------------------------------------------------
"""To precisely perform the normalization, you should update ground/excited state position here """
update = True
meas_q= eval(Raw_data_collect_2Qss[str(['g','g'])].meas_q)

if update:
    Update_Acquisition.g_state(Exper_config,meas_q[0],[result_2Qss['Threshold_info']['Q1']['Ig'],result_2Qss['Threshold_info']['Q1']['Qg']])
    Update_Acquisition.e_state(Exper_config,meas_q[0],[result_2Qss['Threshold_info']['Q1']['Ie'],result_2Qss['Threshold_info']['Q1']['Qe']])
    Update_Acquisition.g_state(Exper_config,meas_q[1],[result_2Qss['Threshold_info']['Q2']['Ig'],result_2Qss['Threshold_info']['Q2']['Qg']])
    Update_Acquisition.e_state(Exper_config,meas_q[1],[result_2Qss['Threshold_info']['Q2']['Ie'],result_2Qss['Threshold_info']['Q2']['Qe']])


    
    
