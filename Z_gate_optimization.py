
from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline
#%% XY_Z_timing_spec -------------------------------------------------------------------------------------------------------------------------

def XY_Z_timing(Active_reset:bool,Active_reset_buffer_time:float,Z_amp:float=0,Z_Du:float=100*1e-9,three_pulse_gap:float=100*1e-9,n_avg:int=1000,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    sche_func =XY_Z_timing_sche
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]      
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Z_delay = ManualParameter(name="Z_delay")
    Z_delay_end= three_pulse_gap*2 + Z_Du + Exper_config.XY_data.pi_01_Du[q]
    Z_delay_samples = np.linspace(0,Z_delay_end, int(round(1e9*Z_delay_end/4)) + 1 )

    sched_kwargs = dict(q=q,
                        Z_delay=Z_delay,
                        three_pulse_gap=three_pulse_gap, 
                        Z_amp=Z_amp,
                        Z_Du=Z_Du,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )

    if run:
        mission =  dict(title="XY_Z_timing",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Z_delay,
                        second_sweep=None,
                        first_samples=Z_delay_samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(three_pulse_gap=three_pulse_gap,
                                        Z_amp=Z_amp,
                                        Z_Du=Z_Du,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,)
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
        sweep_para= np.array(Z_delay_samples[:n_s])
        sched_kwargs['Z_delay']= sweep_para.reshape(sweep_para.shape or (1,))
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        return None, None, None



Raw_data_xyzts, Process_data_xyzts, id_xyzts =  XY_Z_timing(Active_reset=False,
                                                            Active_reset_buffer_time=2*1e-6,
                                                            Z_amp=0.1,
                                                            Z_Du=80*1e-9, #multiples of 4 ns
                                                            three_pulse_gap=100*1e-9, #multiples of 4 ns
                                                            n_avg=200,
                                                            run=True,
                                                            q='q0',
                                                            Save=False,
                                                            Save_additional_args="PA_off") 


#%% Plot data: XY_Z_timing -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=True
q= Raw_data_xyzts.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale)
               )
anal_info= dict(threshold=0.2, # threshold of y values to identify the delay time 
                pi_Du=Exper_config.XY_data.pi_01_Du[q])

result_xyzts= Analysis_engine().Dummy(Raw_data_xyzts,Process_data_xyzts)
XY_Z_delay_info= Visualize().XY_Z_timing(Raw_data_xyzts,Process_data_xyzts,result_xyzts, plot_info,anal_info,Save_figure,Save_graph_path,id_xyzts) 
    
#%% Update (precise) XY_Z delay time -------------------------------------------------------------------------------------------------------------------------

update= True
q= Raw_data_xyzts.meas_q
#! Force the Z delay time to align to the next higher multiple of 4 ns
if update:
    Update_Z_gate.Zq_delay(Exper_config,q,value=Exper_config.Zq_data.Zq_delay[q]+XY_Z_delay_info)



#%% Cryoscpe -------------------------------------------------------------------------------------------------------------------------

def Cryoscpe(Active_reset:bool,Active_reset_buffer_time:float,Z_pulse_correction:bool,freeduration:float,Z_amp:float,Z_Du:float,buffer_time:float,n_avg:int=300,points:int=201,run:bool=True,q='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]      
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_Z_Du = ManualParameter(name="Z_Duration", unit="s", label="Time")
    samples = np.hstack([np.arange(-40,0,Z_Du*1e9/(points-1))*1e-9,np.linspace(0,Z_Du,points)])
    Z_waveform= np.hstack([np.full(len(np.arange(-40,0,Z_Du*1e9/(points-1))),0),np.full(points,Z_amp)])
    sche_func= Cryoscope_sche
    def Cryoscope_tomo(Tomography):
        sched_kwargs = dict(q=q,
                            Tomography=Tomography,
                            freeduration=freeduration,
                            Z_pulse_correction=Z_pulse_correction,
                            Z_amp=Z_amp,
                            Z_Du=Para_Z_Du,
                            buffer_time=buffer_time,
                            Exper_config_input=Exper_config,
                            Anal_config_input=Anal_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
        if run:
            mission=dict(title="Cryoscope",
                        meas_q=q,
                        quantum_device_input=Exper_config.device,
                        meas_ctrl=meas_ctrl,
                        sweep_degree=1,
                        schedule_info=sched_kwargs,
                        schedule_func=sche_func,
                        first_sweep=Para_Z_Du,
                        second_sweep=None,
                        first_samples=samples,
                        second_samples=None,
                        single_shot=False,
                        n_avg_or_shots=n_avg,
                        real_imag=True,
                        times=1,
                        add_kwargs=dict(Z_waveform=Z_waveform,
                                        Z_pulse_correction=Z_pulse_correction,
                                        Z_amp=Z_amp,
                                        Tomography=Tomography,
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,),
                        )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            return dict(Raw_data=Raw_data,Save_data=Save_data)
        else:
            sweep_para= np.array(samples[60])
            sched_kwargs['Z_Du']= sweep_para.reshape(sweep_para.shape or (1,))
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Tomo=['X_pi_2','Y_pi_2']
        Raw_data_collect_T,Process_data_collect_T,Save_data_collect_T={},{},{}
        for k in Tomo:
            print("\033[32m Tomography=\033[0m"+k)
            result= Cryoscope_tomo(k)
            Raw_data_collect_T[k]= result['Raw_data']
            Process_data_collect_T[k]= Data_processing().Contrast_1Q(result['Raw_data'],Exper_config.Acquisition_data.IQ_g)
            Save_data_collect_T[k]=  result['Save_data']
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect_T['X_pi_2'].title
            id= Save_to_Mongo(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect_T))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None
        return Raw_data_collect_T, Process_data_collect_T, id
    else:
        Cryoscope_tomo('X_pi_2')
        Cryoscope_tomo('Y_pi_2')

    return None, None, None



Raw_data_collect_cryo, Process_data_cryo, id_cryo= Cryoscpe(Active_reset=False,
                                                            Active_reset_buffer_time=2*1e-6,
                                                            Z_pulse_correction=False,
                                                            freeduration=120e-9,
                                                            Z_amp=-0.06,
                                                            Z_Du=100*1e-9,
                                                            buffer_time=40*1e-9,
                                                            n_avg=300,
                                                            points=101,
                                                            run=True,
                                                            q='q0',
                                                            Save=False,
                                                            Save_additional_args="PA_off") 

#%% Plot data: Cryoscpe -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=True
q= Raw_data_collect_cryo['X_pi_2'].meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               times_idx=0)
anal_info=dict(n_exp=1)      
result_cryo= Analysis_engine().Dummy(Raw_data_collect_cryo,Process_data_cryo)
cryo_info= Visualize().Cryoscpe(Raw_data_collect_cryo,Process_data_cryo,result_cryo,plot_info,anal_info,Save_figure,Save_graph_path,id_cryo) 
    


#%% Update Cryoscpe_info here -------------------------------------------------------------------------------------------------------------------------

update = True
q= Raw_data_collect_cryo['X_pi_2'].meas_q
if update:
    Update_Z_gate_analysis.Cryoscope(Anal_config,q,cryo_info)


#%% Predistortion Verification

q='q0'
Z_Du=400*1e-9
Z_amp=-0.05
cryo_info= Anal_config.Zq_gate_data.Cryoscope[q]
length= int((Z_Du)*1e9+1)
t_samples,Z_waveform= np.linspace(0,Z_Du,length), np.array([Z_amp]*length)
Z_waveform_New = apply_predistortion(t_samples, Z_waveform, 
                                        cryo_info, 
                                        plot=True)
