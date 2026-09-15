from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline


#%%  iSwap spectroscopy (avoided crossing) -------------------------------------------------------------------------------------------------------------------------

def iSwap_spectroscopy(Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,target_Z1:str='q0',target_Z2:str='q0',target_Zc:str='qc0',Z1_on_off:bool=True,Z2_on_off:bool=True,Zc_on_off:bool=True,sweep_bias:str='Z', Z1_amp_start:float=0,Z1_amp_end:float=0, Z2_amp_start:float=0,Z2_amp_end:float=0, Zc_amp_start:float=0,Zc_amp_end:float=0,xyf_LO:float=4.5*1e9,xyf_max:float=4.5*1e9,xyf_span_Hz:float=200e6,xyamp:float=0.02,n_avg:int=1000,Z_points:int=201,f_points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = iSwap_avoided_crossing_sche
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
    f01_samples = np.linspace(xyf_max-xyf_span_Hz,xyf_max,f_points)
    freq = ManualParameter(name="frequency")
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
       
    spec_sched_kwargs =dict(frequencies=freq,
                            q = q,
                            sweep_bias_q=sweep_bias_q,
                            Z_amp=Para_Z,
                            spec_amp = xyamp,
                            spec_Du  = 200*1e-6,
                            Exper_config_input=Exper_config,
                            Compensated_Z_dict=Compensated_Z_dict,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
    if run:
        add_kwargs.update({'sweep_bias_q':sweep_bias_q})
        add_kwargs.update(target_Z)
        add_kwargs.update(Z_on_off)
        add_kwargs.update(Z_idle)
        add_kwargs.update(dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                        spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=xyf_LO,
                                        Compensated_Z_dict=Compensated_Z_dict,
                                        original_Z_sweep_samples=Z_samples,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,))
        mission =  dict(title="iSwap_spectroscopy",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=Para_Z,
                        first_samples=f01_samples,
                        second_samples=Compensated_Z_dict[sweep_bias_q],
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=add_kwargs,
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False,active_reset=Active_reset)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para1= np.array(f01_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs['Z_amp']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None
    
#! iSwap_spectroscopy: apply three given Z pulse (Q1,Q2,Qc)-> (target_Z1,target_Z2,target_Zc), and XY spec pulse and readout pulse are applied to the same target q.
#! Choose which Z is turn on/off
#! First sweep is the XY frequency, the second sweep is given by "sweep_bias" corresponding to "Z1, Z2 or Zc"
#! Z bias amplitude without sweeping is given by fixed value "Z_amp_start" (if this bias is turned on)

Raw_data_iswap_s,Process_data_iswap_s, id_iswap_s =  iSwap_spectroscopy(Active_reset=True,
                                                                        Active_reset_buffer_time=2*1e-6,
                                                                        target_Z1='q0',
                                                                        target_Z2='q1',
                                                                        target_Zc='qc0',
                                                                        Z1_on_off=True,
                                                                        Z2_on_off=False,
                                                                        Zc_on_off=True,
                                                                        sweep_bias='Z1',
                                                                        Z1_amp_start=0.105,
                                                                        Z1_amp_end= 0.11,
                                                                        Z2_amp_start=-0.5,
                                                                        Z2_amp_end=0.7,
                                                                        Zc_amp_start=-0.01,
                                                                        Zc_amp_end=0.5,
                                                                        xyf_LO      = 4.4*1e9,
                                                                        xyf_max= 4.17*1e9,
                                                                        xyf_span_Hz = 50e6,
                                                                        xyamp       = 0.03,
                                                                        n_avg       = 150,
                                                                        Z_points    = 11,
                                                                        f_points    = 51,
                                                                        run  = True,
                                                                        q    = 'q0', #! target_XY and readout share the same qubit
                                                                        Save = False,
                                                                        Save_additional_args="PA_off")



#%%  Plot data: iSwap spectroscopy (avoided crossing) -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
P_rescale=False
q= Raw_data_iswap_s.meas_q 
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=0, #Z bias linecut
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
fit_info= dict(fxy_cross=3.05*1e9,
               Upper_branch_window_index=[2,57],
               Lower_branch_window_index= [51,-11]
               )

#result_iswap_s= Analysis_engine().iSwap_spectroscopy(Raw_data_iswap_s,Process_data_iswap_s,fit_info)
result_iswap_s= Analysis_engine().Dummy(Raw_data_iswap_s,Process_data_iswap_s)
Visualize().iSwap_spectroscopy(Raw_data_iswap_s,Process_data_iswap_s,result_iswap_s,plot_info,fit_info,Save_figure,Save_graph_path,id_iswap_s)



#%%  CZ spectroscopy (avoided crossing) -------------------------------------------------------------------------------------------------------------------------

def CZ_spectroscopy(target_XY2:str='q1',target_Z1:str='q0',target_Z2:str='q0',target_Zc:str='qc0',Z1_on_off:bool=True,Z2_on_off:bool=True,Zc_on_off:bool=True,sweep_bias:str='Z', Z1_amp_start:float=0,Z1_amp_end:float=0, Z2_amp_start:float=0,Z2_amp_end:float=0, Zc_amp_start:float=0,Zc_amp_end:float=0,xyf_LO:float=4.5*1e9,xyf_span_Hz:float=200e6,xyamp:float=0.02,n_avg:int=1000,Z_points:int=201,f_points:int=200,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func = CZ_avoided_crossing_sche
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=xyf_LO)
    f01_samples = np.linspace(xyf_LO-xyf_span_Hz,xyf_LO,f_points)
    freq = ManualParameter(name="frequency")
    Z_idle= {}
    add_kwargs={}
    if sweep_bias=='Zc':
        str_bias= 'Zc_amp'
        Z_samples = np.linspace(Zc_amp_start,Zc_amp_end,Z_points)
        Z1_bias= Z1_amp_start
        Z2_bias= Z2_amp_start
        Para_Z=Zc_bias = ManualParameter(name="Zc")
        sweep_bias_q= target_Zc
        Z_idle.update({'Z1_idle':Z1_bias,'Z2_idle':Z2_bias})
    elif sweep_bias=='Z1':
        str_bias= 'Z1_amp'
        Z_samples = np.linspace(Z1_amp_start,Z1_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z2_bias= Z2_amp_start
        Para_Z=Z1_bias = ManualParameter(name="Z1")
        sweep_bias_q= target_Z1
        Z_idle.update({'Z2_idle':Z2_bias,'Zc_idle':Zc_bias})
    elif sweep_bias=='Z2':
        str_bias= 'Z2_amp'
        Z_samples = np.linspace(Z2_amp_start,Z2_amp_end,Z_points)
        Zc_bias= Zc_amp_start
        Z1_bias= Z1_amp_start
        Para_Z=Z2_bias = ManualParameter(name="Z2")
        sweep_bias_q= target_Z2
        Z_idle.update({'Z1_idle':Z1_bias,'Zc_idle':Zc_bias})
    else: 
        raise KeyError ('Zc, Z1 or Z2 should not be both sweeping or non-sweeping')
    target_Z= dict(target_Z1=target_Z1,target_Z2=target_Z2,target_Zc=target_Zc)    
    Z_on_off= dict(Z1_on_off=Z1_on_off,Z2_on_off=Z2_on_off,Zc_on_off=Zc_on_off)
    spec_sched_kwargs =dict(frequencies=freq,
                            q = q,
                            target_XY2=target_XY2,
                            target_Z1=target_Z1,
                            target_Z2=target_Z2,
                            target_Zc=target_Zc,
                            Z1_amp=Z1_bias,
                            Z2_amp=Z2_bias,
                            Zc_amp=Zc_bias,
                            spec_amp = xyamp,
                            spec_Du  = 100*1e-6,
                            R_amp         = Exper_config.Readout_data.R_amp,
                            R_duration    = Exper_config.Readout_data.R_duration,
                            R_integration = Exper_config.Readout_data.R_integration,
                            R_inte_delay  = Exper_config.Readout_data.R_inte_delay,
                            Z_on_off=Z_on_off,
                            )
    if run:
        add_kwargs.update({'sweep_bias_q':sweep_bias_q})
        add_kwargs.update(target_Z)
        add_kwargs.update(Z_on_off)
        add_kwargs.update(Z_idle)
        add_kwargs.update(dict(spec_amp='%E' %spec_sched_kwargs['spec_amp'],
                                        spec_Du='%E' %spec_sched_kwargs['spec_Du'],
                                        XY_LO=xyf_LO))
        mission =  dict(title="CZ_spectroscopy",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=2,
                        schedule_info=spec_sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=freq,
                        second_sweep=Para_Z,
                        first_samples=f01_samples,
                        second_samples=Z_samples,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=add_kwargs,
                        )
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data= Measurement_Master(mission)
        Raw_data.Run(multiplexed=False)
        Process_data= Data_processing().Contrast_1Q(Raw_data,Exper_config.Acquisition_data.IQ_g)
        Save_data= Measurement_Save(mission,Raw_data.data_save)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            id= Save_to_Mongo(Save_format(paths,q,Save_additional_args+mission['title'],save_time_info,hw_c,Exper_config,Anal_config,Save_data))
            Write_txt(Save_graph_path,q,Save_additional_args+mission['title'],id,start_time,end_time)
        else: 
            id=None
        return Raw_data, Process_data, id
    else:
        sweep_para1= np.array(f01_samples[:n_s])
        sweep_para2= np.array(Z_samples[:2])
        spec_sched_kwargs['frequencies']= sweep_para1.reshape(sweep_para1.shape or (1,))
        spec_sched_kwargs[str_bias]= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,spec_sched_kwargs)
        return None, None, None
    
#! CZ_spectroscopy: apply three given Z pulse (Q1,Q2,Qc)-> (target_Z1,target_Z2,target_Zc), and XY spec pulse and readout pulse are applied to the same target q.
#! Choose which Z is turn on/off
#! First sweep is the XY frequency, the second sweep is given by "sweep_bias" corresponding to "Z1, Z2 or Zc"
#! Z bias amplitude without sweeping is given by fixed value "Z_amp_start" (if this bias is turned on)
#! target_XY1 and target_XY2 must be different qubits

Raw_data_CZ, Process_data_CZ, id_CZ  =  CZ_spectroscopy(target_XY2='q1',  #! target_XY1 is defined at 'q' 
                                                        target_Z1='q0',
                                                        target_Z2='q1',
                                                        target_Zc='qc0',
                                                        Z1_on_off=True,
                                                        Z2_on_off=True,
                                                        Zc_on_off=True,
                                                        sweep_bias='Z1',
                                                        Z1_amp_start=-0.2,
                                                        Z1_amp_end=0.2,
                                                        Z2_amp_start=-0.5,
                                                        Z2_amp_end=0.5,
                                                        Zc_amp_start=-0.1,
                                                        Zc_amp_end=0.1,
                                                        xyf_LO      = 4.5*1e9,
                                                        xyf_span_Hz = 500e6,
                                                        xyamp       = 0.04,
                                                        n_avg       = 100,
                                                        Z_points    = 21,
                                                        f_points    = 201,
                                                        run  = True,
                                                        q    = 'q0', #! target_XY1 and readout share the same qubit
                                                        Save = False,
                                                        Save_additional_args="PA_off")


#%%  Plot data: CZ spectroscopy (avoided crossing) -------------------------------------------------------------------------------------------------------------------------

Save_figure= True # Without save the data, you can't save the graph
P_rescale=False
q= Raw_data_CZ.meas_q 
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])

result_CZ= Analysis_engine().Dummy(Raw_data_CZ,Process_data_CZ)
Visualize().CZ_spectroscopy(Raw_data_CZ,Process_data_CZ,result_CZ,plot_info,Save_figure,Save_graph_path,id_CZ)
