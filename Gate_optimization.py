from Parameter_Space import*
Exper_config= Experiment_parameters(para,quantum_device,flux_settable_map,meas_device)
Anal_config= Analysis_parameters(Analysis_data)

#%% plot option setting -------------------------------------------------------------------------------------------------------------------------

from Measurement_Master import*
from Save import*
#%matplotlib qt
%matplotlib inline
#%% Double_pi_amp: amplitude calibration -------------------------------------------------------------------------------------------------------------------------

def Double_pi_amp(pi_amp_start:float,pi_amp_end:float,n_avg:int=300,amp_points:int=200,N:int=1,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,q:str='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    sche_func= Double_pi_sche
    amp_samples = np.linspace(pi_amp_start,pi_amp_end,amp_points)
    amp = ManualParameter(name="pi_amp")
    N_pi = ManualParameter(name="Gate_number")
    N_samples = np.arange(0,N+1,1)[1:]
    sched_kwargs = dict(q=q,
                        pi_amp_given=amp,
                        N=N_pi,
                        Exper_config_input=Exper_config,
                        Active_reset=Active_reset,
                        Active_reset_buffer_time= Active_reset_buffer_time,
                        )
    if run:
        mission=dict(title="Double_pi_amp",
                    meas_q=q,
                    quantum_device_input=Exper_config.device,
                    meas_ctrl=meas_ctrl,
                    sweep_degree=2,
                    schedule_info=sched_kwargs,
                    schedule_func=sche_func,
                    first_sweep= amp,
                    second_sweep= N_pi,
                    first_samples=amp_samples,
                    second_samples=N_samples,
                    single_shot=False,
                    n_avg_or_shots=n_avg,
                    real_imag=True,
                    times=1,
                    add_kwargs=dict(Active_reset=Active_reset,
                                    Active_reset_buffer_time=Active_reset_buffer_time,
                                    ),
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
        sweep_para1= np.array(amp_samples[:n_s])
        sweep_para2= np.array(N_samples[:2])
        sched_kwargs['pi_amp_given']= sweep_para1.reshape(sweep_para1.shape or (1,))
        sched_kwargs['N']= sweep_para2.reshape(sweep_para2.shape or (1,))[0]
        pulse_preview(Exper_config.device,sche_func,sched_kwargs)
        
    return None, None, None
    

Raw_data_dopi, Process_data_dopi, id_dopi = Double_pi_amp(pi_amp_start=0.5, 
                                                            pi_amp_end=0.7,
                                                            n_avg=100,
                                                            amp_points=101,
                                                            N=20,       #sweep gate number from 1 to N with interval 1
                                                            Active_reset=True,
                                                            Active_reset_buffer_time=2*1e-6,
                                                            run=True,
                                                            q='q0',
                                                            Save=True,
                                                            Save_additional_args="PA_off") 

#%%   Plot data: Double_pi_amp -------------------------------------------------------------------------------------------------------------------------

P_rescale=False
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_dopi.meas_q
plot_info=dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale),
               linecut=0, 
               readout_qubit_info=True,
               color_bound=False,
               bound_value=[0,1])
fit_info= dict(fit_window_data_index= [[0, 51],[70,100]])      
result_dopi= Analysis_engine().Double_pi_amp(Raw_data_dopi,Process_data_dopi)
pi_opt= Visualize().Double_pi_amp(Raw_data_dopi,Process_data_dopi,result_dopi, plot_info,fit_info,Save_figure,Save_graph_path,id_dopi) 


#%% Update (precise) pi_01_amplitude -------------------------------------------------------------------------------------------------------------------------

update= True
q= Raw_data_dopi.meas_q

if update:
    Update_XY_gate.pi_01_amp(Exper_config,q,value=pi_opt)
    


#%% DRAG pulse calibration -------------------------------------------------------------------------------------------------------------------------

def DRAG_pulse_calibration(Active_reset:bool,Active_reset_buffer_time:float,Z_pulse_correction:bool,freeduration:float,Z_amp:float,Z_Du:float,buffer_time:float,n_avg:int=300,points:int=201,run:bool=True,q='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]      
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    Para_alpha = ManualParameter(name="alpha", unit="", label="")
    samples = np.linspace()
    sche_func= Cryoscope_sche
    def DRAG_cal(sche_type):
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
            mission=dict(title="DRAG_pulse_calibration",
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



Raw_data_collect_cryo, Process_data_cryo, id_cryo= DRAG_pulse_calibration(Active_reset=False,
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



















#%% SQ_RB_characterization -------------------------------------------------------------------------------------------------------------------------

def SQ_RB_characterization(method:str='Standard',interleaved_gate:str='X_pi_2',gate_num_max:int=5,gate_num_interval:int=1,num_samples:int=3,n_avg:int=300,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,plot_qiskit_circuit:bool=False,q='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    N_samples= np.arange(0,gate_num_max+1,gate_num_interval)[1:]
    N_run = np.arange(0,len(N_samples),1)
    Sets_samples = np.arange(0,num_samples,1)
    sche_func= SQ_RB_sche
    Circuit_base= SQ_RB_seq(method=method, #'Standard' 'Interleaved'
                            gate_num=gate_num_max,
                            gate_num_interval=gate_num_interval,
                            interleaved_element=interleaved_gate,
                            num_samples=num_samples) 
    def SQ_RB(N,Sets):
        sched_kwargs = dict(q=q,
                            RB_circuit=Circuit_base['RB_circuit'][N][Sets],
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time=Active_reset_buffer_time,
                            )
        if run:
            mission=dict(title=method+'_'+"SQ_RB",
                            meas_q=q,
                            quantum_device_input=Exper_config.device,
                            meas_ctrl=meas_ctrl,
                            sweep_degree=None,
                            schedule_info=sched_kwargs,
                            schedule_func=sche_func,
                            first_sweep= None,
                            second_sweep= None,
                            first_samples=Sets_samples,
                            second_samples=N_samples,
                            single_shot=False,
                            n_avg_or_shots=n_avg,
                            real_imag=True,
                            times=1,
                            add_kwargs=dict(method=method,
                                        interleaved_gate=interleaved_gate,
                                        gate_num_interval=gate_num_interval,
                                        num_samples=num_samples,
                                        RB_circuit=Circuit_base['RB_circuit'][N][Sets],
                                        Circuit_plot_raw=Circuit_base['Circuit_plot']['raw'][N][Sets],
                                        Circuit_plot_Clifford=Circuit_base['Circuit_plot']['Clifford'][N][Sets],
                                        Active_reset=Active_reset,
                                        Active_reset_buffer_time=Active_reset_buffer_time,),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            return dict(Raw_data=Raw_data,Save_data=Save_data)
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
            if plot_qiskit_circuit:
                Circuit_base['Circuit_plot']['raw'][N][Sets].draw(output="mpl", style="iqp", idle_wires=False,)
                Circuit_base['Circuit_plot']['Clifford'][N][Sets].draw(output="mpl", style="iqp", idle_wires=False)
            else:
                pass
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
        for i in N_run:
            Raw_data,Save_data,Process_data=[],[],[]
            print("\033[32m Gate number sweep idx= %.0f  \033[0m" %(i))
            for j in Sets_samples:
                print("\033[32m Sets sweep idx= %.0f  \033[0m" %(j))
                result=SQ_RB(i,j)
                Raw_data.append(result['Raw_data'])
                Save_data.append(result['Save_data'])
                Process_data.append(Data_processing().Contrast_1Q(result['Raw_data'],Exper_config.Acquisition_data.IQ_g))
            Process_data_collect.append(Process_data)
            Raw_data_collect.append(Raw_data)
            Save_data_collect.append(Save_data)
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect[0][0].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None
        return Raw_data_collect, Process_data_collect, id
    else:
        %matplotlib qt
        SQ_RB(0,0)
    return None, None, None
    


"""Two methods: 'Standard' 'Interleaved'. If you choose 'Interleaved', 
   the interleaved_gate will be applied in sequence. 
   Note: interleaved_gate= 'X_pi_2','X_pi','X_-pi_2','X_-pi','Y_pi_2','Y_pi','Y_-pi_2','Y_-pi'
"""

"""If you want to apply an interleaved RB, please execute the standard RB first !!!"""


Raw_data_collect_SQRB, Process_data_SQRB, id_SQRB = SQ_RB_characterization(method='Standard', #'Standard' 'Interleaved'
                                                                            interleaved_gate='X_pi_2',
                                                                            gate_num_max=400,
                                                                            gate_num_interval=5,
                                                                            num_samples=5,
                                                                            n_avg=200, 
                                                                            Active_reset=True,
                                                                            Active_reset_buffer_time=2*1e-6,
                                                                            run=True, 
                                                                            plot_qiskit_circuit=False, #! make sure that your first sweep gate number isn't very large, otherwise, the plot will be stucked.
                                                                            q='q0',
                                                                            Save=True,
                                                                            Save_additional_args="PA_off") 


#%% Plot data: Standard RB -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=True
q= Raw_data_collect_SQRB[0][0].meas_q
anal_info=dict(SRB_para=Anal_config.XY_gate_data.Standard_RB_1Q[q])
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))
  
%matplotlib inline
result_SQRB= Analysis_engine().SQ_RB(Raw_data_collect_SQRB,Process_data_SQRB)
SRB_info= Visualize().SQ_RB(Raw_data_collect_SQRB,Process_data_SQRB,result_SQRB,anal_info,plot_info,Save_figure,Save_graph_path,id_SQRB) 

#%% Update Standard RB information to Analysis_config -------------------------------------------------------------------------------------------------------------------------

update= True
q= Raw_data_collect_SQRB[0][0].meas_q

if update:
    if Raw_data_collect_SQRB[0][0].add_kwargs['method']=='Standard':
        Update_XY_gate_analysis.Standard_RB_1Q(Anal_config,q,SRB_info)
    else:
        raise ValueError('Update must be done when doing standard RB')
    


#%% Interleaved RB -------------------------------------------------------------------------------------------------------------------------

"""execute the standard RB first !!!"""
"""interleaved_list gives the all characterized gate"""


interleaved_list=['X_pi_2','X_pi','X_-pi_2','X_-pi','Y_pi_2','Y_pi','Y_-pi_2','Y_-pi']
Raw_data_collect_SQRB_I, Process_data_SQRB_I, id_SQRB_I=[],[],[]
for gate in interleaved_list: 
    Raw_data_collect_SQRB_, Process_data_SQRB_, id_SQRB_ = SQ_RB_characterization(method='Interleaved', #'Standard' 'Interleaved'
                                                                                interleaved_gate=gate,
                                                                                gate_num_max=200,
                                                                                gate_num_interval=5,
                                                                                num_samples=5,
                                                                                n_avg=200,
                                                                                Active_reset=False,
                                                                                Active_reset_buffer_time=2*1e-6,
                                                                                run=True,
                                                                                plot_qiskit_circuit=False, #! make sure your first gate number isn't very large, otherwise, the plot will be stucked.
                                                                                q='q0',
                                                                                Save=True,
                                                                                Save_additional_args="PA_off") 
    Raw_data_collect_SQRB_I.append(Raw_data_collect_SQRB_)
    Process_data_SQRB_I.append(Process_data_SQRB_)
    id_SQRB_I.append(id_SQRB_)

#%%   Plot data: Interleaved RB -------------------------------------------------------------------------------------------------------------------------

Save_figure=True # Without save the data, you can't save the graph
P_rescale=True
q= Raw_data_collect_SQRB[0][0].meas_q
anal_info=dict(SRB_para=Anal_config.XY_gate_data.Standard_RB_1Q[q])
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))
     
%matplotlib inline
for i in range(len(interleaved_list)): 
    result_SQRB= Analysis_engine().SQ_RB(Raw_data_collect_SQRB_I[i],Process_data_SQRB_I[i])
    Visualize().SQ_RB(Raw_data_collect_SQRB_I[i],Process_data_SQRB_I[i],result_SQRB,anal_info, plot_info,Save_figure,Save_graph_path,id_SQRB_I[i]) 




#%% SQ purity benchmarking -------------------------------------------------------------------------------------------------------------------------

def SQ_purity_benchmarking(gate_num_max:int=5,gate_num_interval:int=1,num_samples:int=3,n_avg:int=300,Active_reset:bool=False,Active_reset_buffer_time:float=3*1e-6,run:bool=True,plot_qiskit_circuit:bool=False,q='q0',Save:bool=False,Save_additional_args:str=''):
    save_time_info={}
    LO= Exper_config.XY_data.f01[q]+Exper_config.XY_data.IF[q]
    hw_c= set_LO_frequency(Exper_config.device,q=q,type='xy',LO_frequency=LO)
    N_samples= np.arange(0,gate_num_max+1,gate_num_interval)[1:]
    N_run = np.arange(0,len(N_samples),1)
    Sets_samples = np.arange(0,num_samples,1)
    sche_func= SQ_PB_sche
    Circuit_base= SQ_RB_seq(method='Standard', 
                            gate_num=gate_num_max,
                            gate_num_interval=gate_num_interval,
                            interleaved_element=None,
                            num_samples=num_samples) 
    def SQ_RB(N,Sets,Tomography):
        sched_kwargs = dict(q=q,
                            Tomography=Tomography,
                            RB_circuit=Circuit_base['RB_circuit'][N][Sets],
                            Exper_config_input=Exper_config,
                            Active_reset=Active_reset,
                            Active_reset_buffer_time= Active_reset_buffer_time,
                            )
        if run:
            mission=dict(title="SQ_PB",
                            meas_q=q,
                            quantum_device_input=Exper_config.device,
                            meas_ctrl=meas_ctrl,
                            sweep_degree=None,
                            schedule_info=sched_kwargs,
                            schedule_func=sche_func,
                            first_sweep= None,
                            second_sweep= None,
                            first_samples=Sets_samples,
                            second_samples=N_samples,
                            single_shot=False,
                            n_avg_or_shots=n_avg,
                            real_imag=True,
                            times=1,
                            add_kwargs=dict(method='Standard',
                                            gate_num_interval=gate_num_interval,
                                            num_samples=num_samples,
                                            RB_circuit=Circuit_base['RB_circuit'][N][Sets],
                                            Circuit_plot_raw=Circuit_base['Circuit_plot']['raw'][N][Sets],
                                            Circuit_plot_Clifford=Circuit_base['Circuit_plot']['Clifford'][N][Sets],
                                            Active_reset=Active_reset,
                                            Active_reset_buffer_time=Active_reset_buffer_time,),
                            )
            Raw_data= Measurement_Master(mission)
            Raw_data.Run(multiplexed=False,active_reset=Active_reset)
            Save_data= Measurement_Save(mission,Raw_data.data_save)
            return dict(Raw_data=Raw_data,Save_data=Save_data)
        else:
            pulse_preview(Exper_config.device,sche_func,sched_kwargs)
            if plot_qiskit_circuit:
                Circuit_base['Circuit_plot']['raw'][N][Sets].draw(output="mpl", style="iqp", idle_wires=False,)
                Circuit_base['Circuit_plot']['Clifford'][N][Sets].draw(output="mpl", style="iqp", idle_wires=False)
            else:
                pass
    if run:
        start_time= datetime.now()
        save_time_info.update({"Exp_start_time":start_time})  
        Tomo=['I','X_pi_2','Y_pi_2']
        Raw_data_collect_T,Process_data_collect_T,Save_data_collect_T={},{},{}
        for k in Tomo:
            print("\033[32m Tomography=\033[0m"+k)
            Raw_data_collect,Process_data_collect,Save_data_collect=[],[],[]
            for i in N_run:
                Raw_data,Save_data,Process_data=[],[],[]
                print("\033[32m Gate number sweep idx= %.0f  \033[0m" %(i))
                for j in Sets_samples:
                    print("\033[32m Sets sweep idx= %.0f  \033[0m" %(j))
                    result=SQ_RB(i,j,k)
                    Raw_data.append(result['Raw_data'])
                    Save_data.append(result['Save_data'])
                    Process_data.append(Data_processing().Contrast_1Q(result['Raw_data'],Exper_config.Acquisition_data.IQ_g))
                Process_data_collect.append(Process_data)
                Raw_data_collect.append(Raw_data)
                Save_data_collect.append(Save_data)
            Raw_data_collect_T[k]=Raw_data_collect
            Process_data_collect_T[k]=Process_data_collect
            Save_data_collect_T[k]=  Save_data_collect
        Exper_config.get_All_info(q)
        end_time= datetime.now()
        save_time_info.update({"Exp_end_time":end_time})
        if Save is True:
            Save_additional_args+='_'
            title=Save_additional_args+Save_data_collect_T['I'][0][0].title
            id= Save_to_Mongo_in_chunk(Save_format(paths,q,title,save_time_info,hw_c,Exper_config,Anal_config,Save_data_collect_T))
            Write_txt(Save_graph_path,q,title,id,start_time,end_time)
        else: 
            id=None
        return Raw_data_collect_T, Process_data_collect_T, id
    else:
        %matplotlib qt
        SQ_RB(0,0,'I')
        SQ_RB(0,0,'X_pi_2')
        SQ_RB(0,0,'Y_pi_2')

    return None, None, None
    



Raw_data_collect_SQPB, Process_data_SQPB, id_SQPB = SQ_purity_benchmarking (gate_num_max=400,
                                                                            gate_num_interval=5,
                                                                            num_samples=5,
                                                                            n_avg=200,
                                                                            Active_reset=False,
                                                                            Active_reset_buffer_time=2*1e-6,
                                                                            run=True, 
                                                                            plot_qiskit_circuit=False, #! make sure that your first sweep gate number isn't very large, otherwise, the plot will be stucked.
                                                                            q='q0',
                                                                            Save=True,
                                                                            Save_additional_args="PA_off") 


#%% Plot data: SQ_Purity benchmarking -------------------------------------------------------------------------------------------------------------------------
#! Analysis only for normalized probability, i.e, you must have (Ig,Qg) and (Ie,Qe)
Save_figure=True # Without save the data, you can't save the graph
q= Raw_data_collect_SQPB['I'][0][0].meas_q
anal_info=dict(SRB_para=Anal_config.XY_gate_data.Standard_RB_1Q[q])
plot_info= dict(P_rescale=P_rescale,Dis=D_two_states(Exper_config.Acquisition_data.IQ_g[q],Exper_config.Acquisition_data.IQ_e[q],P_rescale))

%matplotlib inline
result_SQPB= Analysis_engine().SQ_PB(Raw_data_collect_SQPB,Process_data_SQPB,plot_info)
SPB_info= Visualize().SQ_PB(Raw_data_collect_SQPB,Process_data_SQPB,result_SQPB,anal_info, plot_info,Save_figure,Save_graph_path,id_SQPB) 

# %%
