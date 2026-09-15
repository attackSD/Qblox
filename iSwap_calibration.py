from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline

#%% iSwap_chevron -------------------------------------------------------------------------------------------------------------------------

def iSwap_chevron(Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,target_pi:str='q0',target_Z1:str='q0',target_Z2:str='q0',target_Zc:str='qc0',Z1_on_off:bool=True,Z2_on_off:bool=True,Zc_on_off:bool=True,sweep_bias:str='Z',freeduration:float=5*1e-6, Z1_amp_start:float=0,Z1_amp_end:float=0, Z2_amp_start:float=0,Z2_amp_end:float=0, Zc_amp_start:float=0,Zc_amp_end:float=0,n_avg:int=300,freeDu_points:int=201,Z_points:int=201,run:bool=True,meas_q:list=['q0'],Save:bool=False,Save_additional_args:str=''):
    Readout_voltage_overflow_shielder(Exper_config,meas_q)
    save_time_info={}
    LO= Exper_config.XY_data.f01[target_pi]+Exper_config.XY_data.IF[target_pi]
    hw_c= set_LO_frequency(Exper_config.device,q=target_pi,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    freeDu_samples = np.linspace(0,freeduration,freeDu_points)
    Z_idle= {}
    add_kwargs={}
    if sweep_bias=='Zc':
        Z_samples = np.linspace(Zc_amp_start,Zc_amp_end,Z_points)
        Z1_bias= Z1_amp_start
        Z2_bias= Z2_amp_start
        Para_Z = ManualParameter(name="Zc")
        sweep_bias_q= target_Zc
        Z_idle.update({target_Z1:[Z1_bias,Z1_on_off],target_Z2:[Z2_bias,Z2_on_off]})
    elif sweep_bias=='Z1':
        Z_samples = np.linspace(Z1_amp_start,Z1_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z2_bias= Z2_amp_start
        Para_Z = ManualParameter(name="Z1")
        sweep_bias_q= target_Z1
        Z_idle.update({target_Z2:[Z2_bias,Z2_on_off],target_Zc:[Zc_bias,Zc_on_off]})
    elif sweep_bias=='Z2':
        Z_samples = np.linspace(Z2_amp_start,Z2_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z1_bias= Z1_amp_start
        Para_Z = ManualParameter(name="Z2")
        sweep_bias_q= target_Z2
        Z_idle.update({target_Z1:[Z1_bias,Z1_on_off],target_Zc:[Zc_bias,Zc_on_off]})
    else: 
        raise KeyError ('Zc, Z1 or Z2 should not be both sweeping or non-sweeping')
    Z_on_off= dict(Z1_on_off=Z1_on_off,Z2_on_off=Z2_on_off,Zc_on_off=Zc_on_off)
    target_Z= dict(target_Z1=target_Z1,target_Z2=target_Z2,target_Zc=target_Zc) 
    Compensated_Z_dict= Flux_Z_gate_compensation(sweep_bias_q,Z_samples,Z_idle,Anal_config,True)
    sche_func= iSwap_sche
    sched_kwargs = dict(q=meas_q,
                        target_pi=target_pi,
                        sweep_bias_q=sweep_bias_q,
                        Z_amp=Para_Z,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Compensated_Z_dict=Compensated_Z_dict,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        single_shot=False,
                        )
    if run:
        add_kwargs.update({'target_pi':target_pi,'sweep_bias_q':sweep_bias_q,'original_Z_sweep_samples':Z_samples})
        add_kwargs.update({'Active_reset':Active_reset,'Active_reset_buffer_time':Active_reset_buffer_time})                      
        add_kwargs.update(target_Z)
        add_kwargs.update(Z_on_off)
        add_kwargs.update(Z_idle)
        mission=dict(title="iSwap_chevron",
                        meas_q=str(meas_q),
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep= Para_Z,
                        second_sweep= Para_free_Du,
                        first_samples=Compensated_Z_dict[sweep_bias_q],
                        second_samples=freeDu_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=add_kwargs,
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=True,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_2Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(meas_q[0])
        Exper_config.get_All_info(meas_q[1])
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        show_args(Raw_data.add_kwargs)
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,meas_q[0]+meas_q[1],Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,meas_q[0]+meas_q[1],Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
        
    else:
        sweep_para1= np.array(freeDu_samples[:n_s])
        sweep_para2= np.array(Compensated_Z_dict[sweep_bias_q][:2])
        sched_kwargs['freeduration']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None,None,None


#! iSWAP chevron: apply three given Z pulse (Q1,Q2,Qc)-> (target_Z1,target_Z2,target_Zc), and one pi pulse to 'target_pi'.
#! Choose which Z is turn on/off
#! First sweep is the freeduration time after pi pulse, the second sweep is given by "sweep_bias" corresponding to "Z1, Z2 or Zc"
#! Z bias amplitude without sweeping is given by fixed value "Z_amp_start" (if this bias is turned on)
#! This experiment is two-qubits multiplexed readout for meas_q=[Q1,Q2]

Raw_data_iswap_c, Process_data_iswap_c, id_iswap_c =  iSwap_chevron(Active_reset=False,
                                                                    Active_reset_buffer_time=2*1e-6,
                                                                    target_pi='q0',
                                                                    target_Z1='q0',
                                                                    target_Z2='q1',
                                                                    target_Zc='qc0',
                                                                    Z1_on_off=True,
                                                                    Z2_on_off=False,
                                                                    Zc_on_off=True,
                                                                    sweep_bias='Z1',
                                                                    freeduration=200*1e-9,
                                                                    Z1_amp_start=-0.09,
                                                                    Z1_amp_end=-0.075,
                                                                    Z2_amp_start=-0.5,
                                                                    Z2_amp_end=0.5,
                                                                    Zc_amp_start=-0.156, 
                                                                    Zc_amp_end=-0.156,
                                                                    n_avg=200,
                                                                    freeDu_points=51,
                                                                    Z_points=41,
                                                                    run=True,
                                                                    meas_q=['q0','q1'],
                                                                    Save=False,
                                                                    Save_additional_args="PA_off",) 
    

#%%  Plot data: iSwap_chevron -------------------------------------------------------------------------------------------------------------------------
P_rescale=False # rescale for both Q1 Q2 readout data
Save_figure=True # Without save the data, you can't save the graph
meas_q= eval(Raw_data_iswap_c.meas_q)
plot_info=dict(P_rescale=P_rescale,
               Dis={meas_q[0]:D_two_states(Exper_config.Acquisition_data.IQ_g[meas_q[0]],Exper_config.Acquisition_data.IQ_e[meas_q[0]],P_rescale),
                    meas_q[1]:D_two_states(Exper_config.Acquisition_data.IQ_g[meas_q[1]],Exper_config.Acquisition_data.IQ_e[meas_q[1]],P_rescale)},
               linecut=40, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
fit_info= dict(fitting_on=False)

result_iswap_c= Analysis_engine().iSwap_chevron(Raw_data_iswap_c,Process_data_iswap_c,fit_info)

swap_opt= Visualize().iSwap_chevron(Raw_data_iswap_c,Process_data_iswap_c,result_iswap_c, plot_info,fit_info,Save_figure,Save_graph_path,id_iswap_c) 


#%% Update Two_qubit_gate iSWAP information here -------------------------------------------------------------------------------------------------------------------------
#! fill in the iSWAP gate condition for only "Z gate information"
#! the pulse length "ts" calibration is filled by the "iSWAP single shot measurement"
update = True
meas_q= eval(Raw_data_iswap_c.meas_q)
Z_swap= -0.0675#swap_opt[meas_q[0]]
show_args(Raw_data_iswap_c.add_kwargs)

if update:
    Update_Two_qubit_gate_analysis.iSWAP(Anal_config,qiqj=meas_q[0]+meas_q[1],
                                         value=dict(Zq1 = Z_swap,
                                                    Zq2 = 0,
                                                    Zc = -0.157,
                                                    ts = None))



#%% iSwap chevron multiplexed single shot -------------------------------------------------------------------------------------------------------------------------

def iSwap_chevron_multiplexed_single_shot(Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,target_pi:str='q0',target_Z1:str='q0',target_Z2:str='q0',target_Zc:str='qc0',Z1_on_off:bool=True,Z2_on_off:bool=True,Zc_on_off:bool=True,sweep_bias:str='Z',freeduration:float=5*1e-6, Z1_amp_start:float=0,Z1_amp_end:float=0, Z2_amp_start:float=0,Z2_amp_end:float=0, Zc_amp_start:float=0,Zc_amp_end:float=0,shots:int=300,freeDu_points:int=201,Z_points:int=201,run:bool=True,meas_q:list=['q0'],Save:bool=False,Save_additional_args:str=''):
    Readout_voltage_overflow_shielder(Exper_config,meas_q)
    save_time_info={}
    LO= Exper_config.XY_data.f01[target_pi]+Exper_config.XY_data.IF[target_pi]
    hw_c= set_LO_frequency(Exper_config.device,q=target_pi,type='xy',LO_frequency=LO)
    Para_free_Du = ManualParameter(name="free_Duration")
    freeDu_samples = np.linspace(0,freeduration,freeDu_points)
    Z_idle= {}
    add_kwargs={}
    if sweep_bias=='Zc':
        Z_samples = np.linspace(Zc_amp_start,Zc_amp_end,Z_points)
        Z1_bias= Z1_amp_start
        Z2_bias= Z2_amp_start
        Para_Z = ManualParameter(name="Zc")
        sweep_bias_q= target_Zc
        Z_idle.update({target_Z1:[Z1_bias,Z1_on_off],target_Z2:[Z2_bias,Z2_on_off]})
    elif sweep_bias=='Z1':
        Z_samples = np.linspace(Z1_amp_start,Z1_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z2_bias= Z2_amp_start
        Para_Z = ManualParameter(name="Z1")
        sweep_bias_q= target_Z1
        Z_idle.update({target_Z2:[Z2_bias,Z2_on_off],target_Zc:[Zc_bias,Zc_on_off]})
    elif sweep_bias=='Z2':
        Z_samples = np.linspace(Z2_amp_start,Z2_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z1_bias= Z1_amp_start
        Para_Z = ManualParameter(name="Z2")
        sweep_bias_q= target_Z2
        Z_idle.update({target_Z1:[Z1_bias,Z1_on_off],target_Zc:[Zc_bias,Zc_on_off]})
    else: 
        raise KeyError ('Zc, Z1 or Z2 should not be both sweeping or non-sweeping')
    Z_on_off= dict(Z1_on_off=Z1_on_off,Z2_on_off=Z2_on_off,Zc_on_off=Zc_on_off)
    target_Z= dict(target_Z1=target_Z1,target_Z2=target_Z2,target_Zc=target_Zc) 
    Compensated_Z_dict= Flux_Z_gate_compensation(sweep_bias_q,Z_samples,Z_idle,Anal_config,True)
    sche_func= iSwap_sche
    sched_kwargs = dict(q=meas_q,
                        target_pi=target_pi,
                        sweep_bias_q=sweep_bias_q,
                        Z_amp=Para_Z,
                        freeduration=Para_free_Du,
                        Exper_config_input=Exper_config,
                        Compensated_Z_dict=Compensated_Z_dict,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        single_shot=True,
                        )
    revised_times,revise_shots= Single_shot_memory_handler(freeDu_points,shots)
    if run:
        add_kwargs.update({'target_pi':target_pi,'sweep_bias_q':sweep_bias_q,'original_Z_sweep_samples':Z_samples})
        add_kwargs.update({'Active_reset':Active_reset,'Active_reset_buffer_time':Active_reset_buffer_time})                      
        add_kwargs.update(target_Z)
        add_kwargs.update(Z_on_off)
        add_kwargs.update(Z_idle)
        mission=dict(title="iSwap chevron multiplexed single shot",
                        meas_q=str(meas_q),
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep= Para_Z,
                        second_sweep= Para_free_Du,
                        first_samples=Compensated_Z_dict[sweep_bias_q],
                        second_samples=freeDu_samples,
                        single_shot=True,
                        n_avg_or_shots=revise_shots,
                        real_imag=True,
                        times=revised_times,
                        add_kwargs=add_kwargs,
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time}) 
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=True,active_reset=Active_reset)
        Process_data= Data_processing().Single_shot_2Q_map(Raw_data,Exper_config.Acquisition_data.IQ_g,Exper_config.Acquisition_data.IQ_e)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(meas_q[0])
        Exper_config.get_All_info(meas_q[1])
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        show_args(Raw_data.add_kwargs)
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo_in_chunk(Save_format(paths,meas_q[0]+meas_q[1],Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,meas_q[0]+meas_q[1],Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
        
    else:
        sweep_para1= np.array(freeDu_samples[:n_s])
        sweep_para2= np.array(Compensated_Z_dict[sweep_bias_q][:2])
        sched_kwargs['freeduration']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None,None,None

#! Single shot version of iSWAP chevron to obtain the P00 P10 P01 P11 information by 2Q threshold acquisition.
#! iSWAP chevron: apply three given Z pulse (Q1,Q2,Qc)-> (target_Z1,target_Z2,target_Zc), and one pi pulse to 'target_pi'.
#! Choose which Z is turn on/off
#! First sweep is the freeduration time after pi pulse, the second sweep is given by "sweep_bias" corresponding to "Z1, Z2 or Zc"
#! Z bias amplitude without sweeping is given by fixed value "Z_amp_start" (if this bias is turned on)
#! This experiment is two-qubits multiplexed readout for meas_q=[Q1,Q2]

Raw_data_iswap_c_ms, Process_data_iswap_c_ms, id_iswap_c_ms = iSwap_chevron_multiplexed_single_shot(Active_reset=False,
                                                                                                    Active_reset_buffer_time=2*1e-6,
                                                                                                    target_pi='q0', 
                                                                                                    target_Z1='q0',
                                                                                                    target_Z2='q1',
                                                                                                    target_Zc='qc0',
                                                                                                    Z1_on_off=True,
                                                                                                    Z2_on_off=False,
                                                                                                    Zc_on_off=True,
                                                                                                    sweep_bias='Z1',
                                                                                                    freeduration=400e-9,
                                                                                                    Z1_amp_start=-0.09,
                                                                                                    Z1_amp_end=-0.075,
                                                                                                    Z2_amp_start=-0.5,
                                                                                                    Z2_amp_end=0.5,
                                                                                                    Zc_amp_start=-0.146,
                                                                                                    Zc_amp_end=0,
                                                                                                    shots=500,    
                                                                                                    freeDu_points=101,
                                                                                                    Z_points=21,
                                                                                                    run=True,
                                                                                                    meas_q=['q0','q1'],
                                                                                                    Save=True,
                                                                                                    Save_additional_args="PA_off",) 
    

#%%  Plot data: iSwap chevron multiplexed single shot -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
meas_q= eval(Raw_data_iswap_c_ms.meas_q)
plot_info=dict(linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
Process_data_iswap_c_ms= Data_processing().Single_shot_2Q_map(Raw_data_iswap_c_ms,Exper_config.Acquisition_data.IQ_g,Exper_config.Acquisition_data.IQ_e)
result_iswap_c_ms= Analysis_engine().iSwap_chevron_multiplexed_single_shot(Raw_data_iswap_c_ms,Process_data_iswap_c_ms)

swap_opt= Visualize().iSwap_chevron_multiplexed_single_shot(Raw_data_iswap_c_ms,Process_data_iswap_c_ms,result_iswap_c_ms, plot_info,Save_figure,Save_graph_path,id_iswap_c_ms) 


#%% Update Two_qubit_gate iSWAP information here -------------------------------------------------------------------------------------------------------------------------
#! fill in the iSWAP gate condition for only "Z gate information"
#! the pulse length "ts" calibration is filled and calibrated by the "iSWAP single shot measurement"
update = True
meas_q= eval(Raw_data_iswap_c_ms.meas_q)
Z_swap= swap_opt[meas_q[0]]
show_args(Raw_data_iswap_c_ms.add_kwargs)

if update:
    Update_Two_qubit_gate_analysis.iSWAP(Anal_config,qiqj=meas_q[0]+meas_q[1],
                                         value=dict(Zq1 = Z_swap,
                                                    Zq2 = -0.5,
                                                    Zc = -0.1,
                                                    ts = None))
    


    