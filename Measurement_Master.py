#%%
from tqdm import tqdm
from Hardware_setting import*
from Fit_library import*
from Pulse_schedule_library import*
from Visualized_library import*
from Parameter_Space import*
import Save


#%%

def Single_shot_memory_handler(sweep_points,shots):
    import math
    total_points= sweep_points*shots
    if total_points>100000:  #typical is 132027, but here is 100000 for simplicity
        revise_times= math.ceil(total_points / 100000)
        revise_shots= int(shots/revise_times)
    else:
        revise_times=1
        revise_shots=shots
    return revise_times,revise_shots

    
def list_to_array_2D(l,first_dim,second_dim):
    return np.array(l).reshape(second_dim,first_dim)


def Readout_voltage_overflow_shielder(Experconfigure,meas_q):
    '''Experconfigure: Class object of experiment configuration
       meas_q: list of measured qubits'''
    V_squ=0
    for q in meas_q:
        V_squ+= (Experconfigure.Readout_data.R_amp[q])**2
    if np.sqrt(V_squ)>1:
        raise ValueError('Sum of readout voltage square must be smaller than 1')
    else:
        pass
    print(V_squ)

def Flux_offset_compensation(sweep_target,sweep_Z_array,Exper_config_input,Anal_config_input):
    q_list= Anal_config_input.q_list
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Z_array= np.zeros(len(q_list), dtype=float)
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    n = len(sweep_Z_array)
    Z_target_array = np.tile(Z_array[:, np.newaxis], (1, n))
    target_idx = q_list.index(sweep_target)
    Z_target_array[target_idx] = sweep_Z_array
    Compensated_Z= np.dot(Inverse_array,Z_target_array)
    Compensated_Z_dict = {name: Compensated_Z[i, :] for i, name in enumerate(q_list)}
    return Compensated_Z_dict

def Sweet_spot_flux_offset_compensation(Exper_config_input,Anal_config_input,sweet_target,sweet_spot_Z):
    q_list= Anal_config_input.q_list
    Z_array= np.zeros(len(q_list), dtype=float)
    target_idx = q_list.index(sweet_target)
    Z_array[target_idx] = sweet_spot_Z
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    Compensated_Z= np.dot(Inverse_array,Z_array)
    Compensated_Z_dict = {name: Compensated_Z[i] for i, name in enumerate(q_list)}
    for i in q_list:
        if i[:2]== 'qc':
                Update_Z_gate.Zc(Exper_config_input,i,Exper_config_input.Zc_data.Zc[i]+Compensated_Z_dict[i])
        else:
                Update_Z_gate.Zq(Exper_config_input,i,Exper_config_input.Zq_data.Zq[i]+Compensated_Z_dict[i])

    return Compensated_Z_dict


def Flux_Z_gate_compensation(sweep_target,sweep_Z_array,idle_Z_dict,Anal_config_input,idle_exist):
    q_list= Anal_config_input.q_list
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Z_array= np.zeros(len(q_list), dtype=float)
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    n = len(sweep_Z_array)
    Z_target_array = np.tile(Z_array[:, np.newaxis], (1, n))
    target_idx = q_list.index(sweep_target)
    Z_target_array[target_idx] = sweep_Z_array
    if idle_exist:
        for i in idle_Z_dict.keys():
            try:
                idle_index= q_list.index(i)
                if idle_Z_dict[i][1]==True:
                    Z_target_array[idle_index, :] = np.full(n, idle_Z_dict[i][0])
                else:
                    pass
            except:
                pass
    Z_target_dict={name: Z_target_array[i, :] for i, name in enumerate(q_list)}
    #print(Z_target_dict)
    Compensated_Z= np.dot(Inverse_array,Z_target_array)
    Compensated_Z_dict = {name: Compensated_Z[i, :] for i, name in enumerate(q_list)}
    #print(Compensated_Z_dict)
    return Compensated_Z_dict


    
class Measurement_Master():
     def __init__(self,mission): 
         self.title= mission['title']
         self.meas_q= mission['meas_q'] #str 
         self.device= mission['quantum_device_input']
         self.meas_ctrl=  mission['meas_ctrl']
         self.sweep_D= mission['sweep_degree'] 
         self.sched_kwargs= mission['schedule_info']
         self.sched_func= mission['schedule_func']
         self.first_sweep= mission['first_sweep']  #ManualParameter
         self.second_sweep= mission['second_sweep'] #ManualParameter
         self.first_samples= mission['first_samples']
         self.second_samples= mission['second_samples']
         self.single_shot= mission['single_shot']
         self.data_points= mission['n_avg_or_shots'] 
         self.real_imag= mission['real_imag']
         self.times= mission['times']
         self.add_kwargs= mission['add_kwargs'] #dict
         self.data_save= []
         self.exp_kwargs={}
         self.exp_kwargs.update(dict(n_avg_or_shots=self.data_points))
         if self.first_sweep==None:
            pass
         elif self.first_sweep!=None:
            if self.second_sweep!=None:
                self.exp_kwargs.update({"Execute_times":self.times,
                                        ('First_sweep: '+self.first_sweep.name):['start '+'%E' %self.first_samples[0],'end '+'%E' %self.first_samples[-1]],
                                        ('Second_sweep: '+self.second_sweep.name):['start '+'%E' %self.second_samples[0],'end '+'%E' %self.second_samples[-1]],
                                            })
                self.first_sweep.batched= True      
                self.second_sweep.batched= False 
            else:
                self.exp_kwargs.update({"Execute_times":self.times,
                            ('First_sweep: '+self.first_sweep.name):['start '+'%E' %self.first_samples[0],'end '+'%E' %self.first_samples[-1]],
                                })
                self.first_sweep.batched= True 
         else:
             self.exp_kwargs.update(self.add_kwargs)  
         #show_args(self.exp_kwargs, title= self.title+ ": Meas.qubit="+self.meas_q)

     def Run(self,multiplexed=False,active_reset=False,default_num_channels=1):     
        if multiplexed==True:
            num_channels=len(eval(self.meas_q))
        else:
            num_channels= default_num_channels
        if active_reset:
            class GettableWithoutThresholds(ScheduleGettable):
                def get(self):
                    data = super().get()
                    return data[:int(default_num_channels*2)]
                
            gettable= GettableWithoutThresholds(self.device,
                                                schedule_function=self.sched_func, 
                                                schedule_kwargs=self.sched_kwargs,
                                                real_imag=self.real_imag,
                                                batched=True,
                                                num_channels=num_channels,)
        else:
            gettable= ScheduleGettable(self.device,
                                        schedule_function=self.sched_func, 
                                        schedule_kwargs=self.sched_kwargs,
                                        real_imag=self.real_imag,
                                        batched=True,
                                        num_channels=num_channels,)
        dummy_rep = ManualParameter("dummy_rep", unit="au", label="repetitions")
        self.device.cfg_sched_repetitions(self.data_points)
        if self.sweep_D==2:
            if self.single_shot:
                self.meas_ctrl.settables([dummy_rep,self.first_sweep,self.second_sweep])
                self.meas_ctrl.setpoints_grid((np.arange(self.data_points),self.first_samples,self.second_samples))
            else:
                self.meas_ctrl.settables([self.first_sweep,self.second_sweep])
                self.meas_ctrl.setpoints_grid((self.first_samples,self.second_samples))
            self.meas_ctrl.gettables(gettable)
        elif self.sweep_D==1:
            if self.single_shot:
                self.meas_ctrl.settables([dummy_rep,self.first_sweep])
                self.meas_ctrl.setpoints_grid((np.arange(self.data_points),self.first_samples))
            else:
                self.meas_ctrl.settables(self.first_sweep)
                self.meas_ctrl.setpoints(self.first_samples)
            self.meas_ctrl.gettables(gettable)

        elif self.sweep_D==None:
            for i in range(self.times):
                self.data_save.append(gettable.get())
                #print(gettable.get())
                if self.times !=1:
                    print("\033[34m Measure %.0f times \033[0m" %(i+1))
                else:
                    pass 
        else:
            raise KeyError('sweep_D must be None, 1 or 2')
        
        if self.sweep_D==None:
            pass 
        else:
            for i in range(self.times):
                ds= self.meas_ctrl.run('Measurement')
                self.data_save.append(ds)
                if self.times !=1:
                   print("\033[34m Measure %.0f times \033[0m" %(i+1))
                else:
                    pass


class Measurement_Save():
     def __init__(self,mission,data): 
         self.title= mission['title']
         self.meas_q= mission['meas_q'] #str 
         self.sweep_D= mission['sweep_degree'] 
         self.first_samples= mission['first_samples']
         self.second_samples= mission['second_samples']
         self.single_shot= mission['single_shot']
         self.data_points= mission['n_avg_or_shots'] 
         self.real_imag= mission['real_imag']
         self.times= mission['times']
         self.add_kwargs= mission['add_kwargs'] #dict
         self.data_save= data
         self.exp_kwargs={}
         self.exp_kwargs.update(dict(n_avg_or_shots=self.data_points))

def mission_Save(mission):
    mission_s={}
    mission_s['title']= mission['title']
    mission_s['meas_q']= mission['meas_q'] #str 
    mission_s['sweep_degree']= mission['sweep_degree'] 
    mission_s['first_samples']= mission['first_samples']
    mission_s['second_samples']= mission['second_samples']
    mission_s['single_shot']= mission['single_shot']
    mission_s['n_avg_or_shots'] = mission['n_avg_or_shots'] 
    mission_s['real_imag']= mission['real_imag']
    mission_s['times']= mission['times']
    mission_s['add_kwargs']= mission['add_kwargs'] #dict
    return mission_s


    
class Data_processing():     
      def __init__(self):
          pass
      
      def S_21(self,Raw_data:Measurement_Master):
          if Raw_data.real_imag==True:
             raise KeyError('real_imag is not matched with data processing type')
          Amp,phase= dataset_to_array(dataset=Raw_data.data_save[0],dims=Raw_data.sweep_D)  #index 0 indicates only one time experiment
          if Raw_data.sweep_D==2:
              output_data=dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,Amplitude=Amp,Phase=phase)
          elif Raw_data.sweep_D==1:
              output_data=dict(first_samples=Raw_data.first_samples,Amplitude=Amp,Phase=phase)
          elif Raw_data.sweep_D==None:
               pass
          else:
              raise KeyError('sweep_D must be None, 1 or 2')
          return output_data
 
      def Contrast_1Q(self,Raw_data:Measurement_Master,IQg):
          data_process=[]
          if Raw_data.real_imag==False:
             raise KeyError('real_imag is not matched with data processing type')
          for i in range(len(Raw_data.data_save)):
            if Raw_data.sweep_D==2:
                I,Q= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                data_process.append(data)
                output_data= dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,data=data_process)
            elif Raw_data.sweep_D==1:
                I,Q= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                data_process.append(data)
                output_data= dict(first_samples=Raw_data.first_samples,data=data_process)
            elif Raw_data.sweep_D==None:
                #Typically, we don't consider do data-taking for many times here
                #So far, this is only used in RB/PB
                I,Q= Raw_data.data_save[0][0],Raw_data.data_save[0][1]
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                output_data= data
            else:
                raise KeyError('sweep_D must be None, 1 or 2')    

          return output_data 
      
      def Contrast_2Q(self,Raw_data:Measurement_Master,IQg):
          data_process={}
          if Raw_data.real_imag==False:
             raise KeyError('real_imag is not matched with data processing type')
          for q in eval(Raw_data.meas_q):
              data_process[q]=[]
              for i in range(len(Raw_data.data_save)):
                    if Raw_data.sweep_D==2:
                        I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                        data= IQ_data_dis(I[q],Q[q],ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q].append(data)
                    elif Raw_data.sweep_D==1:
                        I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                        data= IQ_data_dis(I[q],Q[q],ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q].append(data)
                    elif Raw_data.sweep_D==None:
                        #Typically, we don't consider do data-taking for many times here
                        #So far, this is only used in RB/PB
                        I,Q= Raw_data.data_save[0][0],Raw_data.data_save[0][1]
                        data= IQ_data_dis(I,Q,ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q]= data
                    else:
                        raise KeyError('sweep_D must be None, 1 or 2')    
          if Raw_data.sweep_D==2:
            output_data= dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,data=data_process)
          elif Raw_data.sweep_D==1:
            output_data= dict(first_samples=Raw_data.first_samples,data=data_process)
          elif Raw_data.sweep_D==None:
            output_data= data_process
          else:
            raise KeyError('sweep_D must be None, 1 or 2') 
          return output_data
              
          
      def Single_shot_1Q(self,Raw_data:Measurement_Master):
          return dict(data= Raw_data.data_save)
      
      def Single_shot_2Q(self,Raw_data:Measurement_Master):
          return dict(data= Raw_data.data_save)
      
      def Single_shot_2Q_map(self,Raw_data:Measurement_Master,IQ_g,IQ_e):
          I_stack,Q_stack={},{}
          output_data={}
          for q in eval(Raw_data.meas_q):
                I_,Q_=[],[]
                for i in range(Raw_data.times):
                    I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                    I_.append(I[q])
                    Q_.append(Q[q])
                I_stack[q],Q_stack[q]=np.dstack(I_),np.dstack(Q_)
          q1,q2= eval(Raw_data.meas_q)[0],eval(Raw_data.meas_q)[1]
          thres_q1,thres_q2= dict(Ig=IQ_g[q1][0],Qg=IQ_g[q1][1],Ie=IQ_e[q1][0],Qe=IQ_e[q1][1]),dict(Ig=IQ_g[q2][0],Qg=IQ_g[q2][1],Ie=IQ_e[q2][0],Qe=IQ_e[q2][1])
          Pgg,Pge,Peg,Pee=[],[],[],[]
          if Raw_data.sweep_D==2: #2D map
            for i in range(len(Raw_data.second_samples)):
                for j in range(len(Raw_data.first_samples)):
                        P_result= Multi_threshold_acquisition_statistic([I_stack[q1][i][j],Q_stack[q1][i][j],I_stack[q2][i][j],Q_stack[q2][i][j]],thres_q1,thres_q2)
                        Pgg.append(P_result['Pgg'])
                        Pge.append(P_result['Pge'])
                        Peg.append(P_result['Peg'])
                        Pee.append(P_result['Pee'])
            d1,d2=len(Raw_data.first_samples),len(Raw_data.second_samples)
            output_data.update(dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples))
            Pgg,Pge,Peg,Pee= list_to_array_2D(Pgg,d1,d2),list_to_array_2D(Pge,d1,d2),list_to_array_2D(Peg,d1,d2),list_to_array_2D(Pee,d1,d2)
          elif Raw_data.sweep_D==1: # 1D map
            for j in range(len(Raw_data.first_samples)):
                    P_result= Multi_threshold_acquisition_statistic([I_stack[q1][j],Q_stack[q1][j],I_stack[q2][j],Q_stack[q2][j]],thres_q1,thres_q2)
                    Pgg.append(P_result['Pgg'])
                    Pge.append(P_result['Pge'])
                    Peg.append(P_result['Peg'])
                    Pee.append(P_result['Pee'])
            output_data.update(dict(first_samples=Raw_data.first_samples))
            Pgg,Pge,Peg,Pee= np.array(Pgg),np.array(Pge),np.array(Peg),np.array(Pee)
          output_data.update(dict(Pgg=Pgg,Pge=Pge,Peg=Peg,Pee=Pee))
          return output_data

      def Qubit_state_trace_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0]}
      
      def Qubit_state_single_shot_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0]} #zero index indicates only measure 1 time

      def Qubit_state_single_shot_2Q(self,Raw_data_collect):
          return {str(['g','g']):Raw_data_collect[str(['g','g'])].data_save[0],
                  str(['e','g']):Raw_data_collect[str(['e','g'])].data_save[0],
                  str(['g','e']):Raw_data_collect[str(['g','e'])].data_save[0],
                  str(['e','e']):Raw_data_collect[str(['e','e'])].data_save[0],
                  } #zero index indicates only measure 1 time      

      def Qubit_state_single_shot_1Q_map(self,Raw_data_collect):
            Ig_collect,Qg_collect,Ie_collect,Qe_collect=[],[],[],[]
            for i in range(Raw_data_collect['g'].times):
                I_pre_g,Q_pre_g= dataset_to_array(dataset=Raw_data_collect['g'].data_save[i],dims=Raw_data_collect['g'].sweep_D)
                I_pre_e,Q_pre_e= dataset_to_array(dataset=Raw_data_collect['e'].data_save[i],dims=Raw_data_collect['e'].sweep_D)
                Ig_collect.append(I_pre_g)
                Qg_collect.append(Q_pre_g)
                Ie_collect.append(I_pre_e)
                Qe_collect.append(Q_pre_e)
            Ig_stack,Qg_stack,Ie_stack,Qe_stack= np.dstack(Ig_collect),np.dstack(Qg_collect),np.dstack(Ie_collect),np.dstack(Qe_collect)
            
            State_collect= []
            if Raw_data_collect['g'].sweep_D==2: #2D map
                for i in range(len(Raw_data_collect['g'].second_samples)):
                    data=[]
                    for j in range(len(Raw_data_collect['g'].first_samples)):
                        data.append({'g':[Ig_stack[i][j],Qg_stack[i][j]],'e':[Ie_stack[i][j],Qe_stack[i][j]]})
                    State_collect.append(data)
            elif Raw_data_collect['g'].sweep_D==1: #1D map
                for i in range(len(Raw_data_collect['g'].first_samples)):
                        State_collect.append({'g':[Ig_stack[i],Qg_stack[i]],'e':[Ie_stack[i],Qe_stack[i]]})

            return State_collect
      
      def Single_shot_1Q_map(self,Raw_data):
            I,Q=[],[]
            for i in range(Raw_data.times):
                I_pre_g,Q_pre_g= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                I.append(I_pre_g)
                Q.append(Q_pre_g)
            I_stack,Q_stack= np.dstack(I),np.dstack(Q)
            
            Collect= []
            if Raw_data.sweep_D==2: #2D map
                for i in range(len(Raw_data.second_samples)):
                    data=[]
                    for j in range(len(Raw_data.first_samples)):
                        data.append([I_stack[i][j],Q_stack[i][j]])
                    Collect.append(data)
            elif Raw_data.sweep_D==1: #1D map
                for i in range(len(Raw_data.first_samples)):
                        Collect.append([I_stack[i],Q_stack[i]])
            return Collect
        
      def Three_states_single_shot_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0],'f':Raw_data_collect['f'].data_save[0]} #zero index indicates only measure 1 time

      def RILB_map(self,Raw_data):
            Collect= []
            set_num=Raw_data[0].add_kwargs['Set_number']
            gate_num=Raw_data[0].add_kwargs['Gate_number']
            for i in range(set_num):
                I,Q= [],[]
                for j in range(Raw_data[0].times):
                    I.append(Raw_data[i].data_save[j][0].reshape(Raw_data[0].data_points,gate_num))
                    Q.append(Raw_data[i].data_save[j][1].reshape(Raw_data[0].data_points,gate_num))
                I_stack,Q_stack= np.vstack(I).transpose(),np.vstack(Q).transpose()
                Collect.append([I_stack,Q_stack])
            return Collect
      
      def Correlation_charge_parity_map(self,Raw_data):
            Collect= []
            IQ_data= Raw_data.data_save
            shots= Raw_data.data_points
            for i in range(len(IQ_data)):
                M1,M2=[],[]
                for j in range(len(IQ_data[0])):
                    M1.append([IQ_data[i][j][0][:shots],IQ_data[i][j][1][:shots]])
                    M2.append([IQ_data[i][j][2][:shots],IQ_data[i][j][3][:shots]])
                Collect.append(dict(M1=M1,M2=M2))
            return Collect

      def Charge_parity_map_M1M2(self,Raw_data):
            Collect= []
            IQ_data= Raw_data.data_save
            shots= Raw_data.data_points
            for i in range(len(IQ_data)):
                M1,M2=[],[]
                M1.append([IQ_data[i][0][:shots],IQ_data[i][1][:shots]])
                M2.append([IQ_data[i][2][:shots],IQ_data[i][3][:shots]])
                Collect.append(dict(M1=M1,M2=M2))
            return Collect

      def Readout_abc_calibration(self,Raw_data):
          shots= Raw_data['a'].data_points
          a1,a2= Raw_data['a'].data_save[0][:2],Raw_data['a'].data_save[0][2:]
          b1,b2= Raw_data['b'].data_save[0][:2],Raw_data['b'].data_save[0][2:]
          c1,c2= Raw_data['c'].data_save[0][:2],Raw_data['c'].data_save[0][2:]
          a1,a2 = [arr[:shots] for arr in a1],[arr[:shots] for arr in a2]
          b1,b2 = [arr[:shots] for arr in b1],[arr[:shots] for arr in b2]
          c1,c2 = [arr[:shots] for arr in c1],[arr[:shots] for arr in c2]
          return {'a1':a1,
                  'a2':a2,
                  'b1':b1,
                  'b2':b2,
                  'c1':c1,
                  'c2':c2} 
      def Readout_QND(self,Raw_data):
          shots= Raw_data['a'].data_points
          a1,a2= Raw_data['a'].data_save[0][:2],Raw_data['a'].data_save[0][2:]
          b1,b2= Raw_data['b'].data_save[0][:2],Raw_data['b'].data_save[0][2:]
          a1,a2 = [arr[:shots] for arr in a1],[arr[:shots] for arr in a2]
          b1,b2 = [arr[:shots] for arr in b1],[arr[:shots] for arr in b2]
          return {'a1':a1,
                  'a2':a2,
                  'b1':b1,
                  'b2':b2,} 


class Analysis_engine():     
        def __init__(self): 
            pass

        def Dummy(self,Raw_data,Processed_data):
            analysis_result = Processed_data
            return analysis_result
        
        def Cavity_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            analysis_result = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'],Processed_data['Phase'],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
            return analysis_result

        def Cavity_powerDep_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]
            for i in range(len(Raw_data.second_samples)):
                fit = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'][i],Processed_data['Phase'][i],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result

        def Cavity_FluxDep_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]
            for i in range(len(Raw_data.second_samples)):
                fit = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'][i],Processed_data['Phase'][i],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result

        def Single_shot_ref_check(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]     
            Thermal_P=[]      
            for i in tqdm(range(len(Processed_data['data']))):
                if  Raw_data.add_kwargs['Thermal_detect']:
                    fit= Thermal_population_single_shot_fit_analysis(Processed_data['data'][i],IeQe_guess=fit_info['IeQe_guess'])
                    Collect.append(fit)
                    Thermal_P.append(fit['error_pack']['Thermal'])
                else:
                    fit= Single_shot_ref_fit_analysis(Processed_data['data'][i])
                    Collect.append(fit) 

            # for i in tqdm(range(4)):
            #     if  Raw_data.add_kwargs['Thermal_detect']:
            #         fit= Thermal_population_single_shot_fit_analysis_2(Processed_data['data'][i],Processed_data['data'][i+1],IeQe_guess=fit_info['IeQe_guess'])
            #         Collect.append(fit)
            #         Thermal_P.append(fit['error_pack']['Thermal'])
            #     else:
            #         fit= Single_shot_ref_fit_analysis(Processed_data['data'][i])
            #         Collect.append(fit) 

            analysis_result=dict(data_fit=Collect,Thermal_P=Thermal_P)   
            return analysis_result
                  
        def Two_tone_spec(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result = QS_fit_analysis(Processed_data['data'][0],f=Raw_data.first_samples)
            return analysis_result

        def Rabi(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result= Rabi_fit_analysis(Processed_data['data'][0],samples=Raw_data.first_samples,Du=float(Raw_data.add_kwargs['XY_duration']))
            return analysis_result

        def Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(len(Processed_data['data'])):
                fit= T2_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                # if fit.attrs['T2_fit']<200*1e-6:
                #     T2_us.append(fit.attrs['T2_fit']*1e6)
                # else:
                #     pass
                Real_detune.append(fit.attrs['f']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result

        def Virtual_Z_Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(len(Processed_data['data'])):
                fit= T2_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                Real_detune.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result
        
        def Ramsey_charge_parity(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_1_us=[]
            Real_detune_1=[]
            T2_2_us=[]
            Real_detune_2=[]
            for i in range(len(Processed_data['data'])):
                fit= Charge_parity_switch_Ramsey_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_1_us.append(fit.attrs['T2_1']*1e6)
                Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                T2_2_us.append(fit.attrs['T2_2']*1e6)
                Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
                # if fit.attrs['T2_1']<100*1e-6 and fit.attrs['T2_2']<100*1e-6:
                #     Collect.append(fit)
                #     T2_1_us.append(fit.attrs['T2_1']*1e6)
                #     Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                #     T2_2_us.append(fit.attrs['T2_2']*1e6)
                #     Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_1_us=T2_1_us,Real_detune_1=Real_detune_1,T2_2_us=T2_2_us,Real_detune_2=Real_detune_2)
            return analysis_result

        def Ramsey_spec(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            fit_detune=[]
            for i in range(len(Raw_data.second_samples)):
                fit= T2_fit_analysis(data=Processed_data['data'][0][i],freeDu=Raw_data.first_samples,T2_guess=20e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                fit_detune.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,fit_detune=fit_detune)
            return analysis_result

        def Zgate_Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(Raw_data.times):
                for j in range(len(Raw_data.second_samples)):
                    fit= T2_fit_analysis(data=Processed_data['data'][i][j],freeDu=Raw_data.first_samples,T2_guess=20e-6)
                    Collect.append(fit)
                    T2_us.append(fit.attrs['T2_fit']*1e6)
                    Real_detune.append(fit.attrs['f']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result

        def T1(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T1_us=[]
            for i in range(len(Processed_data['data'])):
                fit= T1_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T1_guess=20e-6)
                Collect.append(fit)
                T1_us.append(fit.attrs['T1_fit']*1e6)
                # if fit.attrs['T1_fit']<200*1e-6:
                #     T1_us.append(fit.attrs['T1_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T1_us=T1_us)
            return analysis_result 

        def Zgate_T1(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T1_us=[]
            for i in range(Raw_data.times):
                for j in range(len(Raw_data.second_samples)):
                    fit= T1_fit_analysis(data=Processed_data['data'][i][j],freeDu=Raw_data.first_samples,T1_guess=20e-6)
                    Collect.append(fit)
                    T1_us.append(fit.attrs['T1_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T1_us=T1_us)
            return analysis_result

        def Spin_echo(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2e_us=[]
            for i in range(len(Processed_data['data'])):
                fit= T2e_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2e_guess=20e-6)
                Collect.append(fit)
                T2e_us.append(fit.attrs['T2e_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T2e_us=T2e_us)
            return analysis_result
        
        def Zgate_Twotone(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result       

        def Zgate_Twotone_Coupler(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result        

        def Qubit_state_single_shot_1Q(self,Processed_data,anal_info):
            if anal_info['analysis_cloud_number']==2:
                # print('Pgg',np.count_nonzero(np.array(Processed_data['g'][2]) == 0)/len(Processed_data['g'][2]))
                # print('Peg',np.count_nonzero(np.array(Processed_data['g'][2]) == 1)/len(Processed_data['g'][2]))
                # print('Pge',np.count_nonzero(np.array(Processed_data['e'][2]) == 0)/len(Processed_data['g'][2]))
                # print('Pee',np.count_nonzero(np.array(Processed_data['e'][2]) == 1)/len(Processed_data['g'][2]))
                return Qubit_state_single_shot_fit_analysis(Processed_data,T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'])
            elif anal_info['analysis_cloud_number']==4:
                return Four_states_single_shot_analysis_pre_ge(Processed_data,IQf_guess=anal_info['IQf_guess'],IQd_guess=anal_info['IQd_guess'],f01=anal_info['f01'])

        def Three_states_single_shot(self,Processed_data,anal_info):
            if anal_info['analysis_cloud_number']==3:
                return Three_states_single_shot_fit_analysis(Processed_data,T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'])
            elif anal_info['analysis_cloud_number']==4:
                return Four_states_single_shot_analysis_pre_gef(Processed_data,IQf_guess=anal_info['IQf_guess'],IQd_guess=anal_info['IQd_guess'],f01=anal_info['f01'])

        def Multiplex_single_shot_2Q(self,Processed_data_collect,anal_info):
            return Multiplex_assignment_matrix_analysis(data=Processed_data_collect, T1=anal_info['T1_2Q'],f01=anal_info['f01_2Q'], tau=anal_info['tau_2Q'])

        def Readout_amp_F_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            f_points= len(Raw_data_collect['g'].first_samples)
            p_points= len(Raw_data_collect['g'].second_samples)

            for i in tqdm(range(p_points)):
                dummy=[]
                for j in range(f_points):
                    dummy.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i][j],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']))
                analysis_result_collect.append(dummy)
            return analysis_result_collect
        
        def Readout_amp_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            points= len(Raw_data_collect[0]['g'].first_samples)
            for i in tqdm(range(points)):
                analysis_result_collect.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'],fixed_sigma_on=anal_info['fixed_sigma_on'],fixed_sigma_value=anal_info['fixed_sigma_value']))
            return analysis_result_collect
        
        def Readout_inte_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            points= len(Raw_data_collect[0]['g'].first_samples)
            for i in tqdm(range(points)):
                analysis_result_collect.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']))
            return analysis_result_collect

        def Double_pi_amp(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            fit_f=[]
            for i in range(len(Raw_data.first_samples)):
                fit= Swap_fit_analysis(data=np.array(Processed_data['data'][0]).transpose()[i],samples=Raw_data.second_samples,xlabel=r"$N_{2\pi}\ $")
                Collect.append(fit)
                fit_f.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,fit_f=fit_f)
            return analysis_result

        def SQ_RB(self,Raw_data,Processed_data):
            return SQ_RB_analysis(Processed_data,Raw_data[0][0].first_samples,Raw_data[0][0].second_samples)

        def SQ_PB(self,Raw_data,Processed_data,plot_info):
            return SQ_PB_analysis(Processed_data,Raw_data['I'][0][0].first_samples,Raw_data['I'][0][0].second_samples,plot_info['Dis'])

        def iSwap_chevron(self,Raw_data,Processed_data,fit_info):
            if fit_info['fitting_on']==True:
                Collect={}
                fit_f={}
                for q in eval(Raw_data.meas_q):
                    Collect[q]=[] 
                    fit_f[q]=[]
                    for i in range(len(Raw_data.first_samples)):
                        fit= iSwap_fit_analysis(data=Processed_data['data'][q][0].transpose()[i],freeDu=Raw_data.second_samples)
                        Collect[q].append(fit)
                        fit_f[q].append(fit.attrs['f'])
                analysis_result=dict(data_fit=Collect,fit_f=fit_f)
                return analysis_result
            else:
                pass
        
        
        def Charge_parity_switching(self,Processed_data,anal_info): 
            if anal_info['analysis_cloud_number']==4:
                sequence_label_collect,filter_sequence_label_collect,sequence_phase_deg_collect=[],[],[]
                cloud_phase,Center_fit= Phase_threshold_circle_fit(anal_info['IQ_g'] ,anal_info['IQ_e'], anal_info['IQ_f'], anal_info['IQ_d'],anal_info['analysis_cloud_number'])
                for i in tqdm(range(len(Processed_data['data']))):    
                    filter_sequence_label,sequence_label,sequence_phase_deg= Phase_threshold_acquisition(Processed_data['data'][i],cloud_phase,Center_fit,anal_info['analysis_cloud_number'])
                    sequence_label_collect.append(sequence_label)
                    filter_sequence_label_collect.append(filter_sequence_label)
                    sequence_phase_deg_collect.append(sequence_phase_deg)
                analysis_result=dict(cloud_phase_deg=np.rad2deg(cloud_phase),filter_sequence_label=filter_sequence_label_collect,sequence_label=sequence_label_collect,sequence_phase_deg=sequence_phase_deg_collect) 
            elif anal_info['analysis_cloud_number']==2:
                analysis_result,P1_array=[],[]
                for i in tqdm(range(len(Processed_data))):
                    M1=SQ_threshold_acquisition(Processed_data[i]['M1'][0],anal_info['IQ_g'] ,anal_info['IQ_e'])
                    M2=SQ_threshold_acquisition(Processed_data[i]['M2'][0],anal_info['IQ_g'] ,anal_info['IQ_e'])
                    fit= Thermal_population_single_shot_fit_analysis(Processed_data[i]['M1'][0],anal_info['IQ_e'])
                    analysis_result.append(dict(M1=M1,M2=M2,fit=fit))
            return analysis_result

        def Ramsey_charge_parity_versus_ng(self,Raw_data:Measurement_Master,Processed_data,anal_info):
            Collect=[] 
            T2_1_us=[]
            Real_detune_1=[]
            T2_2_us=[]
            Real_detune_2=[]
            for i in range(len(Raw_data.second_samples)):
                fit= Charge_parity_switch_Ramsey_fit_analysis(data=Processed_data['data'][0][i],freeDu=Raw_data.first_samples,T2_guess=50e-6)
                Collect.append(fit)
                T2_1_us.append(fit.attrs['T2_1']*1e6)
                Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                T2_2_us.append(fit.attrs['T2_2']*1e6)
                Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
            charge_disper_result= charge_spec_fit(Raw_data.second_samples, Real_detune_1, Real_detune_2,anal_info['f01'],anal_info['f_guess'])
            analysis_result=dict(data_fit=Collect,T2_1_us=T2_1_us,Real_detune_1=Real_detune_1,T2_2_us=T2_2_us,Real_detune_2=Real_detune_2,charge_disper_result=charge_disper_result)
            return analysis_result

        def Ac_stark_shift(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result   
         
        def Readout_pulse_shaping(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result    

        def Flux_crosstalk_two_tone(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            V_target, V_meas=[],[]
            for i in range(len(Raw_data.first_samples)):
                max_index= np.argmax(Processed_data['data'][0].transpose()[i])
                V_target.append(Raw_data.first_samples[i]) 
                V_meas.append(Raw_data.second_samples[max_index])
            fit= Flux_crosstalk_linear_fit(V_target,V_meas,fit_window_data_index = fit_info['fit_window_data_index'])
            analysis_result = dict(data= Processed_data,max_data_cor=dict(V_target=V_target,V_meas=V_meas),fit=fit)
            return analysis_result
        
        def iSwap_spectroscopy(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect1,Collect2=[],[] 
            idx= find_nearest(Raw_data.first_samples,fit_info['fxy_cross'])
            data1= Processed_data['data'][0][:, :idx]
            data2= Processed_data['data'][0][:, idx:]
            for i in range(len(Raw_data.second_samples)):
                fit1= QS_fit_analysis(data1[i],f=Raw_data.first_samples[:idx])
                fit2= QS_fit_analysis(data2[i],f=Raw_data.first_samples[idx:])
                Collect1.append(fit1)
                Collect2.append(fit2)
            analysis_result=dict(data_fit1=Collect1,data_fit2=Collect2)
            return analysis_result     

        def iSwap_chevron_multiplexed_single_shot(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result = Processed_data
            return analysis_result

        def RILB(self,Raw_data:Measurement_Master,Processed_data,plot_info):
            state_label=[]
            Circuit= Raw_data[0].add_kwargs['Circuit_base']
            for i in range(Raw_data[0].add_kwargs['Set_number']):
                data=[]
                for j in range(Raw_data[0].add_kwargs['Gate_number']):
                    data.append(SQ_threshold_acquisition([Processed_data[i][0][j],Processed_data[i][1][j]],IQ_g=plot_info['IQ_g'],IQ_e=plot_info['IQ_e'])['label'])
                state_label.append(data)
            return dict(state_label=state_label,Circuit=Circuit)

        def Correlation_charge_parity_switching(self,Raw_data:Measurement_Master,Processed_data,anal_info): 
            analysis_result= []
            for i in tqdm(range(len(Processed_data))):
                M1_,M2_= [],[]
                Collect= []
                for j in range(len(Processed_data[i]['M1'])):
                    M1_.append(SQ_threshold_acquisition_error_filter(Processed_data[i]['M1'][j],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])['label'])
                    M2_.append(SQ_threshold_acquisition_error_filter(Processed_data[i]['M2'][j],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])['label'])
                    CP= CP_probabilities(M1_[j],M2_[j])
                    Collect.append(CP)
                P_data= {k: np.array([d[k] for d in Collect]) for k in Collect[0]}
                analysis_result.append(CP_correlation_analysis(tau_m= Raw_data.add_kwargs['correlation_time_samples']+Raw_data.add_kwargs['ringdown'],
                                                               P_data= P_data))
            return analysis_result

        def QND_fidelity(self,Processed_data,anal_info):
            a1,a2= Processed_data['a1'],Processed_data['a2']
            b1,b2= Processed_data['b1'],Processed_data['b2'] 
            return dict(First=Qubit_state_single_shot_fit_analysis({'g':a1,'e':b1},T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']),
                        Second=Qubit_state_single_shot_fit_analysis({'g':a2,'e':b2},T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']),
                        Mix_data=QND_fidelity_analysis({'g':[a1[0],a1[1],a2[0],a2[1]],'e':[b1[0],b1[1],b2[0],b2[1]]}),)




class Visualize():     
        def __init__(self):
            pass
       
        def Large_range_spec(self,Analysis_result,Save,Save_graph_path,id):
            fig= plot_cavity_spectrum(Analysis_result['first_samples'],Analysis_result['Amplitude'],Analysis_result['Phase'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Large_range_spectrum"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Cavity_spec(self,Analysis_result,Save,Save_graph_path,id):
            fig= Resonator_analysis_plot(Analysis_result)
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Cavity_spec"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            
        def Cavity_powerDep_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig1= Resonator_analysis_plot(Analysis_result['data_fit'][plot_info['linecut']])
            y_label= Raw_data.meas_q+' Readout amplitude'+" [V]"
            if plot_info['data_type']=='Amplitude':
                z_data= Process_data['Amplitude']
            elif plot_info['data_type']=='Phase': 
                z_data= Process_data['Phase']
            fig2= plot_2D_cavitypowerdep(Process_data['first_samples']/1e9,Process_data['second_samples'],z_data,
                                        label=["Frequency [GHz]",y_label],
                                        title="One tone PowerDep "+Raw_data.meas_q,
                                        S21_normalize = plot_info['S21_normalize'],
                                        data_type     = plot_info['data_type'], #'Amplitude' or 'Phase'
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut  = False,
                                        linecut       = 0)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cavity_powerDep_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Cavity_powerDep_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Cavity_FluxDep_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            
            bias_label="Z"+Raw_data.add_kwargs['target_q'][1:]+" offset [V]"
            fig1= Resonator_analysis_plot(Analysis_result['data_fit'][plot_info['linecut']])
            if fit_info['Fitting_on']==True:
                M,N,F,fig2= Resonator_Fluxdep_fit_parameters_plot(Analysis_result['data_fit'],
                                                                    bias_label = bias_label,
                                                                    bias_array = Raw_data.add_kwargs['original_Z_sweep_samples'],
                                                                    fit_window_data_index = fit_info['fit_window_data_index'], #fitting window
                                                                    )
                for i in range(len(N)):
                    print('sweet spot=',np.around(N[i],5),' R_F=',np.around(F[i],5),' with idx=',i)
            else:
                M,N,F=None,None,None  
            if plot_info['data_type']=='Amplitude':
                z_data= Process_data['Amplitude'].transpose()
            elif plot_info['data_type']=='Phase': 
                z_data= Process_data['Phase'].transpose()    
            fig3= plot_2D_cavityfluxdep(Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['first_samples']/1e9,z_data,
                                        label = [bias_label,"Frequency [GHz]"],
                                        title = "One tone FluxDep "+Raw_data.meas_q,
                                        S21_normalize = plot_info['S21_normalize'],
                                        data_type     = plot_info['data_type'], #'Amplitude' or 'Phase'
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut  = False,
                                        linecut       = 0,
                                        fit_plot      = fit_info['Fitting_on'],
                                        fit_info      = [M,N],)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cavity_FluxDep_spec_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if fit_info['Fitting_on']==True:
                        fig2.savefig(Save_graph_path+"Cavity_FluxDep_spec_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Cavity_FluxDep_spec_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return N,F
  
        def Single_shot_ref_check(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            loop=4
            if Raw_data.add_kwargs['Thermal_detect'] is True:
                f01=plot_info['f01']
                fig1,fig2= Thermal_population_single_shot_plot(Process_data['data'][linecut],Analysis_result['data_fit'][linecut],y_scale='log')
                show_args(Analysis_result['data_fit'][linecut]['error_pack'],title='Readout analysis (error budget)')
                fig3= P_th_hist_plot(Analysis_result['Thermal_P'] ,f01=f01,loop=loop)
                fig4= P_th_cdf_plot(Analysis_result['Thermal_P'] ,f01=f01,loop=loop)
                fig5= P_th_Timeflow_plot(Analysis_result['Thermal_P'] ,f01=f01,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop)
                fig6,fig7,fig8,fig9= SQ_state_Timeflow_single_shot_ref_plot(Process_data['data'][linecut],plot_info['Reset_time'],plot_info['IQ_g'],plot_info['IQ_e'],plot_info['R_integration'])
                #fig10,fig11,T1_s= T1_Timeflow_from_single_shot_plot(Process_data['data'],plot_info['Realtime'],plot_info['total_exp_time'],plot_info['Reset_time'],plot_info['IQ_g'],plot_info['IQ_e'],plot_info['R_integration'])
                fig10= Single_shot_2D_hist_plot(Process_data['data'][linecut]) 
                print('average_P_1=', np.mean(np.array(Analysis_result['Thermal_P']))*100,'%')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Single_shot_ref_check_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Single_shot_ref_check_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Single_shot_ref_check_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Single_shot_ref_check_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Single_shot_ref_check_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Single_shot_ref_check_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Single_shot_ref_check_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Single_shot_ref_check_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Single_shot_ref_check_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)   
                        fig10.savefig(Save_graph_path+"Single_shot_ref_check_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)               
                #return T1_s         
            else:  
                fig1,fig2,fig3= Single_shot_fit_plot(Analysis_result['data_fit'][linecut]) 
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Single_shot_ref_check_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Single_shot_ref_check_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Single_shot_ref_check_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)  

        def Two_tone_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Two_tone_spec"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Two_tone_powerDep(self,Raw_data,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,'XY amp'+' [V]'],
                            title="Two tone powerdep "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = True,
                            linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Two-tone-powerdep_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])

        def Rabi(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Rabi"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
        
        def f_Rabi(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"f_Rabi"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_hist= Analysis_result['T2_us']
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_hist) !=1:
                fig2= hist_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig3= cdf_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig4= Timeflow_plot(T2_hist, ylabel=r"$T_{2}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig5= f01_Timeflow_plot(Actual_detune, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= Welch_PSD_analysis(T2_hist, ylabel=r' $S_{T_{2}}\ [\mu s^{2}$/Hz]',analysis_type='Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= Welch_PSD_analysis(Actual_detune, ylabel=r' $S_{f_{01}}\ [\rm{Hz}^{2}$/Hz]',analysis_type='Frequency',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig8= f01_hist_plot(Actual_detune)
                print('average_actual_detune=', np.average(np.array(Actual_detune))*1e-6,'MHz')
                print('average_T2=', np.mean(np.array(T2_hist)),'us')
                print('T2_std=',np.std(np.array(T2_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Ramsey_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig6.savefig(Save_graph_path+"Ramsey_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig7.savefig(Save_graph_path+"Ramsey_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Virtual_Z_Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            f01_spec= anal_info['f01_spec'] 
            Ec         = f01_spec['Ec']
            Ejmax      = f01_spec['Ejmax']   
            m_fit      = f01_spec['m']
            phi_offset = f01_spec['phi_offset']
            d_fit      = f01_spec['d']
            f01_target= anal_info['f01']- Actual_detune[0]  
            def equation(phi_ex):
                return Transmon(phi_ex, m_fit, Ejmax, Ec, phi_offset, d_fit) - f01_target
            sol = root_scalar(equation, bracket=anal_info['Fitted_detuning_versus_Z_voltage_guess_range'], method='brentq')
            print(f"phi_ex = {sol.root}",'V')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Virtual_Z_Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
 

        def Ramsey_charge_parity(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_1_hist= Analysis_result['T2_1_us']
            Actual_detune_1= Analysis_result['Real_detune_1']
            T2_2_hist= Analysis_result['T2_2_us']
            Actual_detune_2= Analysis_result['Real_detune_2']
            Ave_detune= 0
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_1_hist) !=1:
                fig2= hist_plot(T2_1_hist, xlabel=r"$T_{2}(1)\  [\mu$s]")
                fig3= hist_plot(T2_2_hist, xlabel=r"$T_{2}(2)\  [\mu$s]")
                fig4,fig5,Ave_detune,filter_f01_bar= f01_Charge_parity_timeflow_plot(Actual_detune_1,Actual_detune_2,filter_on=True, ng_precise_normalize=plot_info['ng_precise_normalize'],precise_max_delta_f01=plot_info['precise_max_delta_f01'],Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= T2_Charge_parity_timeflow_plot(T2_1_hist,T2_2_hist, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= f01_hist_plot(filter_f01_bar)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_charge_parity_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_1_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_charge_parity_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_charge_parity_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_charge_parity_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_charge_parity_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Ramsey_charge_parity_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Ramsey_charge_parity_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Ave_detune*1e6
        
        def Ramsey_charge_parity_versus_ng(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_1_hist= Analysis_result['T2_1_us']
            Actual_detune_1= Analysis_result['Real_detune_1']
            T2_2_hist= Analysis_result['T2_2_us']
            Actual_detune_2= Analysis_result['Real_detune_2']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis']) 
            fig2= charge_spec_plot(Actual_detune_1,Actual_detune_2,Analysis_result['charge_disper_result'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_charge_parity_versus_ng_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ramsey_charge_parity_versus_ng_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Analysis_result['charge_disper_result']

        def Ramsey_charge_parity_f01_bar(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_hist= Analysis_result['T2_us']
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_hist) !=1:
                fig2= hist_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig3= cdf_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig4= Timeflow_plot(T2_hist, ylabel=r"$T_{2}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig5= Detuning_Timeflow_plot(Actual_detune, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= f01_hist_plot(Actual_detune)
                print('average_actual_detune=', np.average(np.array(Actual_detune))*1e-6,'MHz')
                print('Max. delta_f01=',np.max(Actual_detune)*1e-6,'MHz')
                print('average_T2=', np.mean(np.array(T2_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
    
        def Ramsey_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fit_detune_spec= Analysis_result['fit_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['first_samples']*1e6,Process_data['second_samples']/1e9,Process_data['data'][0], # 0 means zero times
                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,r"$f_{XY}\ $[GHz]"],
                            title="Ramsey spec "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            R=Ramsey_spec_F_fit(fit_detune_spec,Process_data['second_samples'],fit_info['fit_window_data_index'])
            fig3= Ramsey_spec_fit_plot(R)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_spec_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ramsey_spec_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Ramsey_spec_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            return R
        
        def Zgate_Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            times= Raw_data.times
            times_idx=plot_info['times_idx']
            T2_bp= Analysis_result['T2_us']
            Real_detune_bp= Analysis_result['Real_detune']
            xlabel= "Z"+Raw_data.meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= Z_bias_error_bar_plot(times,Process_data['second_samples'],T2_bp,xlabel=xlabel,ylabel=r"$T_{2}\  [\mu$s]",inverse_ylabel=r"$\Gamma_{2}\  [1/\mu$s]") 
            fig3= Ramsey_F_Z_bias_error_bar_plot(times,Process_data['second_samples'],Real_detune_bp,xlabel=xlabel)
            
            found_data= show_above_threshold(data=T2_bp,threshold_low=plot_info['threshold_low'],threshold_high=plot_info['threshold_high'])
            if plot_info['plot_data_above_threshold']:
                for i in range(len(found_data)):
                    Fit_analysis_plot(Analysis_result['data_fit'][found_data[i][0]],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig4= plot_2D(Process_data['second_samples'],Process_data['first_samples']*1e6,Process_data['data'][times_idx].transpose(),
                            label=[xlabel,r"$t_{f}$"+r"$\ [\mu$s]" ],
                            title="Zgate Ramsey "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,) 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            
        def T1(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            
            linecut=plot_info['linecut']
            T1_hist= Analysis_result['T1_us'] 
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale =plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T1_hist) !=1:
                fig2= hist_plot(T1_hist ,xlabel=r"$T_{1}\  [\mu$s]")
                fig3= cdf_plot(T1_hist ,xlabel=r"$T_{1}\  [\mu$s]")
                fig4= Timeflow_plot(T1_hist ,ylabel=r"$T_{1}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 
                fig5= Welch_PSD_analysis(T1_hist ,ylabel=r' $S_{T_{1}}\ [\mu s^{2}$/Hz]',analysis_type = 'Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            print('average_T1=', np.mean(np.array(T1_hist)),'us')
            print('T1_std=',np.std(np.array(T1_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"T1_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T1_hist) !=1:
                        fig2.savefig(Save_graph_path+"T1_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"T1_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"T1_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig5.savefig(Save_graph_path+"T1_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Zgate_T1(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            times= Raw_data.times
            times_idx=plot_info['times_idx']
            Z_vs_f01_conversion= plot_info['Z_vs_f01_conversion']
            T1_bp= Analysis_result['T1_us']
            xlabel= "Z"+Raw_data.meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if plot_info['convert_bias_to_f01'] == True:
                fig2= Z_bias_f01_T1_plot(times=times, Z_bias= Process_data['second_samples'],data=T1_bp,f01_spec=Z_vs_f01_conversion,bias_to_Ej_Ec=[0,0.1,0.2])
            else: 
                fig2= Z_bias_error_bar_plot(times=times,Z_bias= Process_data['second_samples'],data=T1_bp,xlabel=xlabel,ylabel=r"$T_{1}\  [\mu$s]",inverse_ylabel=r"$\Gamma_{1}\  [1/\mu$s]")
            fig3= Zgate_T1_Swap_plot(times=times,Z_bias= Process_data['second_samples'],
                               convert_bias_to_f01 = plot_info['convert_bias_to_f01'],
                               Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],
                               data=T1_bp,f01_spec=Z_vs_f01_conversion,xlabel=xlabel)
            found_data= show_above_threshold(data=T1_bp,threshold_low=plot_info['threshold_low'],threshold_high=plot_info['threshold_high'])
            if plot_info['plot_data_above_threshold']:
                for i in range(len(found_data)):
                    Fit_analysis_plot(Analysis_result['data_fit'][found_data[i][0]],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig4= plot_2D(Process_data['second_samples'],Process_data['first_samples']*1e6,Process_data['data'][times_idx].transpose(),
                    label=[xlabel,r"$t_{f}$"+r"$\ [\mu$s]" ],
                    title="Zgate T1 "+Raw_data.meas_q,
                    readout_qubit_info= plot_info['readout_qubit_info'],
                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                    color_bound   = plot_info['color_bound'],
                    bound_value   = plot_info['bound_value'],
                    plot_linecut = False,
                    linecut      = linecut,) 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_T1_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_T1_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_T1_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_T1_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Spin_echo(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut']
            T2e_hist= Analysis_result['T2e_us'] 
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale =plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2e_hist) !=1:
                fig2= hist_plot(T2e_hist ,xlabel=r"$T_{2e}\  [\mu$s]")
                fig3= cdf_plot(T2e_hist ,xlabel=r"$T_{2e}\  [\mu$s]")
                fig4= Timeflow_plot(T2e_hist ,ylabel=r"$T_{2e}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 
                fig5= Welch_PSD_analysis(T2e_hist ,ylabel=r' $S_{T_{2e}}\ [\mu s^{2}$/Hz]',analysis_type = 'Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            print('average_T2e=', np.mean(np.array(T2e_hist)),'us')
            print('T2e_std=',np.std(np.array(T2e_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Spin_echo_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2e_hist) !=1:
                        fig2.savefig(Save_graph_path+"Spin_echo_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Spin_echo_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Spin_echo_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig5.savefig(Save_graph_path+"Spin_echo_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def Zgate_Twotone(self,Raw_data_collect,Process_data_collect,Analysis_result_collect,fit_info,plot_info,Save,Save_graph_path,id_collect):
            data_idx = plot_info['data_idx']
            linecut     = plot_info['linecut']
            Ec_given    = fit_info['Ec_given']
            fit_window_data_index= fit_info['fit_window_data_index']
            ylabel= "Z"+Raw_data_collect[0].meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result_collect[data_idx]['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data_collect[data_idx]['first_samples']/1e9,Raw_data_collect[data_idx].add_kwargs['original_Z_sweep_samples'],Process_data_collect[data_idx]['data'][0],
                            label=[r"$f_{XY}\ $[GHz]",ylabel],
                            title="Zgate two tone "+Raw_data_collect[0].meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)

            M = Qubit_spectrum_analysis(Raw_data_collect[0].meas_q,
                                        Raw_data_collect,Analysis_result_collect,
                                        Ec_given = Ec_given,
                                        fit_window_data_index = fit_window_data_index,
                                        bias_to_Ej_Ec         = [0,0.1,0.2],
                                        fit_filter            = False,
                                        fit_error_threshold   = 0.01)

            fig3= Fit_analysis_plot(M, P_rescale = plot_info['P_rescale'],Dis = plot_info['Dis']) 
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data_collect[data_idx]['second_samples'][linecut])
            Ec         = M.attrs['Ec']
            Ejmax      = M.attrs['Ejmax_fit']   
            m      = M.attrs['m_fit']
            phi_offset = M.attrs['phi_offset_fit']
            d      = M.attrs['d_fit']
            Z_bias     = M.coords['Z'].to_numpy()
            fit_data   = M.data_vars['data'].to_numpy()
            sweet_Z = M.coords['para_fit'].to_numpy()[np.argmax(M.data_vars['fitting'].to_numpy())]
            fig4= plot_2D_Zgate_two_tone_combined(Process_data_collect,
                                                    label = [r"$f_{XY}\ $[GHz]",ylabel],
                                                    title = "Zgate two tone "+Raw_data_collect[0].meas_q,
                                                    readout_qubit_info= plot_info['readout_qubit_info'],
                                                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                                    color_bound   = plot_info['color_bound'],
                                                    bound_value   = plot_info['bound_value'],
                                                    )
            if Save:
                if id_collect[0] ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Twotone_1"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Twotone_2"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_Twotone_3"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_Twotone_4"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                
            return dict(Z_bias=Z_bias,fit_data=fit_data,Ec=Ec,Ejmax=Ejmax,m=m,phi_offset=phi_offset,d=d,sweet_Z=sweet_Z)

        def Zgate_Twotone_Coupler(self,Raw_data_collect,Process_data_collect,Analysis_result_collect,fit_info,plot_info,Save,Save_graph_path,id_collect):
            data_idx = plot_info['data_idx']
            linecut     = plot_info['linecut']
            Ec_given    = fit_info['Ec_given']
            fit_window_data_index= fit_info['fit_window_data_index']
            ylabel= "Z"+Raw_data_collect[0].add_kwargs['Z_target_q'][1:]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result_collect[data_idx]['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data_collect[data_idx]['first_samples']/1e9,Process_data_collect[data_idx]['second_samples'],Process_data_collect[data_idx]['data'][0],
                            label=[r"$f_{XY}\ ($"+Raw_data_collect[0].add_kwargs['XY_target_q']+") [GHz]",ylabel],
                            title="Zgate two tone coupler "+Raw_data_collect[0].meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data_collect[data_idx]['second_samples'][linecut])
            if Save:
                if id_collect[0] ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Twotone_coupler_1"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Twotone_coupler_2"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

                
 

        def Qubit_state_single_shot_1Q(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            if anal_info['analysis_cloud_number']==2:
                fig1= Single_shot_Rawdata_plot(Processed_data)
                fig2,fig3= Qubit_state_single_shot_plot(Analysis_result)
                Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data['g'],SQ_thres=dict(Ig=Analysis_result['Ig'],Qg=Analysis_result['Qg'],Ie=Analysis_result['Ie'],Qe=Analysis_result['Qe']))
                Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data['e'],SQ_thres=dict(Ig=Analysis_result['Ig'],Qg=Analysis_result['Qg'],Ie=Analysis_result['Ie'],Qe=Analysis_result['Qe']))
                M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
                fig4= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                fig5= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct counting')
                fig6= Single_shot_2D_hist_plot(Processed_data['g']) 
                fig7= Single_shot_2D_hist_plot(Processed_data['e']) 
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                IQg= [Analysis_result['error_pack']['Ig'],Analysis_result['error_pack']['Qg']]
                IQe= [Analysis_result['error_pack']['Ie'],Analysis_result['error_pack']['Qe']]
                sig= Analysis_result['fit_pack'][5]
                central_deviation_thres_mulitplyer=2
                M1= SQ_threshold_acquisition_error_filter(Processed_data['g'],IQg,IQe,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                M2= SQ_threshold_acquisition_error_filter(Processed_data['e'],IQg,IQe,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)

                fig8,P1= Filtered_single_shot_data_plot(M1,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                fig9,P2= Filtered_single_shot_data_plot(M2,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                M_direct_filtered=np.array([[P1['Pg'],P1['Pe']],[P2['Pg'],P2['Pe']]])
                fig10= Plot_assignment_matrix_SQ(M_direct_filtered,Q=Raw_data_collect['g'].meas_q,title='Direct counting (data filtering)')

                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
            elif anal_info['analysis_cloud_number']==4:
                fig1=Raw_data_hist_plot(Analysis_result)
                fig2= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                M_direct=Four_states_threshold_acquisition_pre_ge(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct count')
                fig4=Four_states_single_shot_plot_pre_ge(Analysis_result)
                fig5,fig6=Four_states_threshold_plot_pre_ge(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Three_states_single_shot(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            if anal_info['analysis_cloud_number']==3:
                fig1= Three_states_single_shot_Rawdata_plot(Processed_data)
                fig2= Three_states_single_shot_plot(Analysis_result)
                M_direct=Three_state_threshold_acquisition(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                fig4= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct counting')
                fig5,fig6=Three_states_threshold_plot(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                fig7= Single_shot_2D_hist_plot(Processed_data['g']) 
                fig8= Single_shot_2D_hist_plot(Processed_data['e'])
                fig9= Single_shot_2D_hist_plot(Processed_data['f']) 
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Three_states_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Three_states_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Three_states_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Three_states_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"Three_states_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"Three_states_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
    
            elif anal_info['analysis_cloud_number']==4:
                fig1=Raw_data_hist_plot(Analysis_result)
                fig2= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                M_direct=Four_states_threshold_acquisition_pre_gef(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct count')
                fig4=Four_states_single_shot_plot_pre_gef(Analysis_result)
                fig5,fig6=Four_states_threshold_plot_pre_gef(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Three_states_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Three_states_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Three_states_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Three_states_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Three_states_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Three_states_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Multiplex_single_shot_2Q(self,Raw_data_collect,Processed_data,Analysis_result,Save,Save_graph_path,id):
            fig1= Multi_2Q_single_shot_Rawdata_plot(Processed_data)
            fig2= Plot_assignment_matrix_2Q(Analysis_result['M'],Q1Q2=['Q1','Q2'])
            fig3,fig4= Multi_2Q_single_shot_plot(Analysis_result['fit_results'])
            show_args(Analysis_result['error_pack_Q1'],title='Readout analysis for Q1 (error budget)')
            show_args(Analysis_result['error_pack_Q2'],title='Readout analysis for Q2 (error budget)')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Multiplex_single_shot_2Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Multiplex_single_shot_2Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Multiplex_single_shot_2Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Multiplex_single_shot_2Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         

        def Qubit_state_Avgtimetrace(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            fig1= Qubit_state_Avgtimetrace_plot(Processed_data,IF=anal_info['Digital_down_convert_IF'],trace_recordlength=anal_info['trace_recordlength'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Qubit_state_Avgtimetrace_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Readout_amp_F_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut_p= plot_info['linecut_p']
            linecut_f= plot_info['linecut_f']
            q= Raw_data['g'].meas_q
            f_samples= Raw_data['g'].first_samples
            p_samples= Raw_data['g'].second_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut_p][linecut_f])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut_p][linecut_f])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut_p][linecut_f]['g'],SQ_thres=dict(Ig=Analysis_result[linecut_p][linecut_f]['Ig'],Qg=Analysis_result[linecut_p][linecut_f]['Qg'],Ie=Analysis_result[linecut_p][linecut_f]['Ie'],Qe=Analysis_result[linecut_p][linecut_f]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut_p][linecut_f]['e'],SQ_thres=dict(Ig=Analysis_result[linecut_p][linecut_f]['Ig'],Qg=Analysis_result[linecut_p][linecut_f]['Qg'],Ie=Analysis_result[linecut_p][linecut_f]['Ie'],Qe=Analysis_result[linecut_p][linecut_f]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut_p][linecut_f]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut R_amp= %.3f \033[0m" %p_samples[linecut_p])
            print("\033[34m Current linecut R_F= %.3f \033[0m" %f_samples[linecut_f])
            show_args(Analysis_result[linecut_p][linecut_f]['error_pack'],title='Readout analysis (error budget)')
            Fit_result,f_eff_bare=Readout_F_opt_Fit(Analysis_result[linecut_p],f_samples,target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
            fig6= Resonator_analysis_plot(Fit_result['g_fit'])
            fig7= Resonator_analysis_plot(Fit_result['e_fit'])
            fig8= Readout_opt_resonator_analysis_plot(Fit_result['g_fit'],Fit_result['e_fit'])
            fig9,f_bare_info= Readout_F_amp_opt_resonator_analysis_plot(f_samples,p_samples,Analysis_result,target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'],
                                                                        plot_idx=plot_info['plot_amp_index'],fit_idx=fit_info['fit_amp_index'], f_bare=fit_info['f_bare_given'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return f_bare_info
            
        def Readout_amp_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut= plot_info['linecut']
            q= Raw_data[0]['g'].meas_q
            p_samples= Raw_data[0]['g'].second_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['g'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['e'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut value= %.3f \033[0m" %p_samples[linecut])
            show_args(Analysis_result[linecut]['error_pack'],title='Readout analysis (error budget)')
            fig6,fig7,Safe_amp,Best_SNR_amp= Readout_opt_amp_plot(p_samples,Analysis_result)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_amp_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_amp_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_amp_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_amp_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_amp_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_amp_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Readout_amp_optimization_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
        
        def Readout_inte_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut= plot_info['linecut']
            q= Raw_data[0]['g'].meas_q
            in_samples= Raw_data[0]['g'].first_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['g'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['e'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut value= %.3f \033[0m" %(in_samples[linecut]*1e9),'ns')
            show_args(Analysis_result[linecut]['error_pack'],title='Readout analysis (error budget)')
            linecut_target,tau_target,fig6= Readout_opt_inte_plot(Analysis_result,in_samples,plot_info['Target_Fs_value'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_inte_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_inte_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_inte_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_inte_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_inte_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_inte_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return linecut_target,tau_target

        def Double_pi_amp(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fit_f_spec= Analysis_result['fit_f']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            pi_opt=Ramsey_spec_F_fit(fit_f_spec,Process_data['first_samples'],fit_info['fit_window_data_index'])
            fig2= Swap_f_fit_plot(pi_opt,r"$\pi_{amp}\ $"+'[V]')
            fig3= plot_2D_with_lines(Process_data['first_samples'],Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                                    label=[r"$\pi_{amp}\ $"+'[V]' ,r"$N_{2\pi}\ $"],
                                    title="Double_pi_amp_"+Raw_data.meas_q,
                                    readout_qubit_info= plot_info['readout_qubit_info'],
                                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                    color_bound   = plot_info['color_bound'],
                                    bound_value   = plot_info['bound_value'],
                                    plot_linecut = False,
                                    linecut      = linecut,
                                    vertical=True,
                                    horizontal=False,
                                    vertical_X_value=pi_opt['central'],
                                    horizontal_Y_value=None)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Double_pi_amp_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Double_pi_amp_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Double_pi_amp_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['first_samples'][linecut])
            return pi_opt['central']
   
        def SQ_RB(self,Raw_data,Process_data,Analysis_result,anal_info,plot_info,Save,Save_graph_path,id):
            if Raw_data[0][0].add_kwargs['method']=='Standard':
                fig1=SQ_RB_analysis_plot(RB_method='Standard',SRB_results=Analysis_result,IRB_results=None,
                                        interleaved_gate=None,
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
                SQ_RB_info= Analysis_result
            else:
                fig1=SQ_RB_analysis_plot(RB_method='Interleaved',SRB_results=anal_info['SRB_para'],IRB_results=Analysis_result,
                                        interleaved_gate=Raw_data[0][0].add_kwargs['interleaved_gate'],
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
                SQ_RB_info= anal_info['SRB_para']
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"SQ_RB"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return SQ_RB_info
        
        def SQ_PB(self,Raw_data,Process_data,Analysis_result,anal_info, plot_info,Save,Save_graph_path,id):
            fig1=SQ_PB_analysis_plot(Analysis_result,SRB_results=anal_info['SRB_para'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"SQ_PB"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Coherence_monitor(self,result_combined,plot_info,Save,Save_graph_path,id):
            fig1= Coherence_monitor_plot(result_combined,f01=plot_info['f01'],
                                         Realtime=plot_info['Realtime'],
                                         total_exp_time=plot_info['total_exp_time'])
            fig2,fig3= Cross_correlation_plot(result_combined)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def Coherence_monitor_2Q(self,result_combined,plot_info,Save,Save_graph_path,id):
            fig1= Coherence_monitor_plot_2Q(result_combined,f01=plot_info['f01'],
                                         Realtime=plot_info['Realtime'],
                                         total_exp_time=plot_info['total_exp_time'])
            fig2,fig3= Cross_correlation_plot_2Q(result_combined)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_2Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_2Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_2Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def XY_Z_timing(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            fig1, align_time =XY_Z_timing_plot(Process_data['first_samples'],Process_data['data'][0],anal_info['threshold'],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            predict_aligned_time= Raw_data.add_kwargs['three_pulse_gap']+(1/2)*anal_info['pi_Du']+(1/2)*Raw_data.add_kwargs['Z_Du']
            print("Predict pulse aligned time=",predict_aligned_time)
            XY_Z_delay_info= 1e-9*round(align_to_4ns(align_time-predict_aligned_time)*1e9)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"XY_Z_timing_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return XY_Z_delay_info
        
        def Cryoscpe(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            fig1,fig2,fig3,fig4,fig5,cryo_info=Cryoscope_plot(Process_data,times_idx=plot_info['times_idx'],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],Z_waveform=Raw_data['X_pi_2'].add_kwargs['Z_waveform'],n_exp=anal_info['n_exp'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cryoscpe_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Cryoscpe_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Cryoscpe_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Cryoscpe_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Cryoscpe_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return cryo_info
        
        def Cryoscpe_combined(self,cryo_info_without_correction,cryo_info_with_correction):
            Cryoscope_correction_plot(cryo_info_without_correction,cryo_info_with_correction)
 

        def iSwap_chevron(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            swap_opt_collect={}
            for q in eval(Raw_data.meas_q):
                ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
                if fit_info['fitting_on']==True:
                    fit_f_spec= Analysis_result['fit_f'][q]
                    fig1= Fit_analysis_plot(Analysis_result['data_fit'][q][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q])
                    swap_opt=Rabi_spec_F_fit(fit_f_spec,Raw_data.add_kwargs['original_Z_sweep_samples'])
                    swap_opt_collect[q]=swap_opt['central']
                    fig2= Swap_f_fit_plot(swap_opt,ylabel)
                    fig3= plot_2D_with_lines(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['data'][q][0].transpose(), # 0 means zero times
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel],
                                            title="iSwap chevron "+q,
                                            readout_qubit_info= plot_info['readout_qubit_info'],
                                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q],
                                            color_bound   = plot_info['color_bound'],
                                            bound_value   = plot_info['bound_value'],
                                            plot_linecut = False,
                                            linecut      = linecut,
                                            vertical=False,
                                            horizontal=True,
                                            vertical_X_value=None,
                                            horizontal_Y_value=swap_opt['central'])
                    print(swap_opt_collect)
                else:
                    fig1= plot_2D_with_lines(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['data'][q][0].transpose(), # 0 means zero times
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel],
                                            title="iSwap chevron "+q,
                                            readout_qubit_info= plot_info['readout_qubit_info'],
                                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q],
                                            color_bound   = plot_info['color_bound'],
                                            bound_value   = plot_info['bound_value'],
                                            plot_linecut = True,
                                            linecut      = linecut,
                                            vertical=False,
                                            horizontal=None,
                                            vertical_X_value=None,
                                            horizontal_Y_value=None)
                
                if Save:
                    if id==None:
                        pass
                    else:
                        if fit_info['fitting_on']==True:
                            fig1.savefig(Save_graph_path+q+"iSwap_chevron_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig2.savefig(Save_graph_path+q+"iSwap_chevron_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig3.savefig(Save_graph_path+q+"iSwap_chevron_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        else:
                            fig1.savefig(Save_graph_path+q+"iSwap_chevron_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            

        def iSwap_spectroscopy(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,ylabel],
                            title="iSwap spectroscopy "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            #fig2= Fit_analysis_plot(Analysis_result['data_fit1'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            #fig3= Fit_analysis_plot(Analysis_result['data_fit2'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            #fig4= Avoid_crossing_fit_plot(Raw_data.add_kwargs['original_Z_sweep_samples'],Analysis_result,xlabel,fit_info['Upper_branch_window_index'],fit_info['Lower_branch_window_index'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"iSwap_spectroscopy_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    #fig2.savefig(Save_graph_path+"iSwap_spectroscopy_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    #fig3.savefig(Save_graph_path+"iSwap_spectroscopy_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def iSwap_chevron_multiplexed_single_shot(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            P_list= ["Pgg","Pge","Peg","Pee"]
            fig_list=[]
            for i in P_list:
                if i== "Pgg":
                    z_label= r"$P_{00}$"
                elif i== "Pge":
                    z_label= r"$P_{01}$"
                elif i== "Peg":
                    z_label= r"$P_{10}$"
                elif i== "Pee":
                    z_label= r"$P_{11}$"
                fig= plot_2D_2Q_population(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data[i].transpose(), 
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel,z_label],
                                            title="iSwap chevron ")
                fig_list.append(fig)

            if Save:
                if id==None:
                    pass
                else:
                    for i in range(len(fig_list)):
                        fig_list[i].savefig(Save_graph_path+"iSwap_spectroscopy_"+str(i)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def CZ_spectroscopy(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,ylabel],
                            title="CZ spectroscopy "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"CZ_spectroscopy_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
        
        def Charge_parity_switching(self,Raw_data:Measurement_Master,Process_data,Analysis_result_cps,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut']
            loop=1
            Delta_f01= Analysis_result_ram['Real_detune']
            single_exp_time= Raw_data.add_kwargs['single_exp_time']
            HMM_analysis_on= anal_info['HMM_analysis_on']
            SD,Gamma_p,P1_array,Collect_ss=[],[],[],[]
            
            max_delta_f01= anal_info['precise_max_delta_f01']
            def delta_f01_to_ng(delta_f01_data):
                ratio = delta_f01_data / max_delta_f01
                safe_ratio = np.clip(ratio, -1.0, 1.0)
                return np.arccos(safe_ratio) / (2 * np.pi)
            ng= delta_f01_to_ng(np.array(Delta_f01))
            max_ng= delta_f01_to_ng(Raw_data.add_kwargs['Min_Delta_f01'])
            if anal_info['analysis_cloud_number']==2: 
                fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[linecut],single_exp_time)
                P= Parity_transformation(Analysis_result_cps[linecut])
                for i in range(len(Process_data)):
                    fit = Analysis_result_cps[i]['fit']
                    Collect_ss.append(fit)
                    P1_array.append(fit['error_pack']['Thermal'])
                flow=np.linspace(0,(single_exp_time)*Raw_data.data_points,Raw_data.data_points+1)[1:]
                if HMM_analysis_on:
                    fig3,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=True)
                    fig4,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= result['f']
                else:
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= result['f']
                

                for i in range(len(Analysis_result_cps)):
                    if HMM_analysis_on:
                        P= Parity_transformation(Analysis_result_cps[i])
                        _,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=False)
                        if HMM_succ:
                            _,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                            SD.append(result['SD'])
                            Gamma_p.append(result['Gamma_p'])
                        else:
                            SD.append(None)
                            Gamma_p.append(None)
                    else:
                        P= Parity_transformation(Analysis_result_cps[i])
                        _,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])


            elif anal_info['analysis_cloud_number'] !=2:
                fig1,fig2= Phase_Timeflow_plot(Process_data['data'][linecut],Analysis_result_cps['cloud_phase_deg'],Analysis_result_cps['sequence_phase_deg'][linecut],Analysis_result_cps['sequence_label'][linecut],single_exp_time,anal_info['analysis_cloud_number'])
                P= Parity_transformation(Analysis_result_cps['filter_sequence_label'][linecut])
                flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps['filter_sequence_label'][linecut])-1),len(Analysis_result_cps['filter_sequence_label'][linecut]))[1:]
                fig3= Parity_Timeflow_plot(flow,P)
                fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                
                f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                for i in range(len(Process_data['data'])):
                    P= Parity_transformation(Analysis_result_cps['filter_sequence_label'][i])
                    result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])
            print("Current linecut P1=",P1_array[linecut]*100,"%")
            if HMM_analysis_on:
                fig5, Gamma_p_filter= Parity_switch_HMM_Welch_PSD_analysis_average(f_SD,SD,ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'],Gamma_p,single_exp_time=single_exp_time,loop=loop)
            else:
                fig5, Gamma_p_filter= Parity_switch_Welch_PSD_analysis_average(f_SD,SD,ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'],Gamma_p,single_exp_time=single_exp_time,loop=loop)


            fig6, data_idx= ng_threshold_data_Timeflow_plot(ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            fig7= hist_plot(np.array(Gamma_p_filter) ,xlabel=r"$\Gamma_{p}\ $[1/s]",loop=loop)
            fig8= cdf_plot(np.array(Gamma_p_filter) ,xlabel=r"$\Gamma_{p}\ $[1/s]",loop=loop)
            fig9= Gamma_p_timeflow_plot(Gamma_p, ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'] ,anal_info['max_ng_thres'],Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop) 

            fig10= P1_timeflow_plot(P1_array, ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'] ,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop) 
            fig11,fig12= Thermal_population_single_shot_plot(Process_data[linecut]['M1'][0],Collect_ss[linecut],y_scale='log')
            print("ng_thres=",'[',anal_info['min_ng_thres'],',',anal_info['max_ng_thres'],']') 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Charge_parity_switching_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Charge_parity_switching_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Charge_parity_switching_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Charge_parity_switching_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Charge_parity_switching_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Charge_parity_switching_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Charge_parity_switching_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Charge_parity_switching_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Charge_parity_switching_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig10.savefig(Save_graph_path+"Charge_parity_switching_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig11.savefig(Save_graph_path+"Charge_parity_switching_11"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig12.savefig(Save_graph_path+"Charge_parity_switching_12"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

            return dict(P1=P1_array,Gamma_p=Gamma_p,max_ng=max_ng,ng=ng)

        def Charge_parity_switching_2Q(self,meas_q,Raw_data:Measurement_Master,Process_data,Analysis_result_cps,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            Q1,Q2= meas_q[0],meas_q[1]
            P_collect={}
            Gamma_p_collect={}
            for q in meas_q:
                if id != None:
                    if q==Q1:
                        id_new= id+'_'+Q1
                        Min_Delta_f01= 'Min_Delta_f01_Q1'
                    elif q==Q2:
                        id_new= id+'_'+Q2
                        Min_Delta_f01= 'Min_Delta_f01_Q2'
                else:
                    if q==Q1:
                        Min_Delta_f01= 'Min_Delta_f01_Q1'
                    elif q==Q2:
                        Min_Delta_f01= 'Min_Delta_f01_Q2'

                linecut=plot_info['linecut']
                Delta_f01= Analysis_result_ram[q]['Real_detune']
                single_exp_time= Raw_data[q].add_kwargs['single_exp_time']
                SD,Gamma_p=[],[]
                if anal_info['analysis_cloud_number']==2: 
                    fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[q][linecut],single_exp_time)
                    P= Parity_transformation(Analysis_result_cps[q][linecut]['label'])
                    P_collect[q]=P
                    flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps[q][linecut]['label'])-1),len(Analysis_result_cps[q][linecut]['label']))[1:]
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                    for i in range(len(Process_data[q]['data'])):
                        P= Parity_transformation(Analysis_result_cps[q][i]['label'])
                        result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])
                        

                elif anal_info['analysis_cloud_number'] !=2:
                    fig1,fig2= Phase_Timeflow_plot(Process_data[q]['data'][linecut],Analysis_result_cps[q]['cloud_phase_deg'],Analysis_result_cps[q]['sequence_phase_deg'][linecut],Analysis_result_cps[q]['sequence_label'][linecut],single_exp_time,anal_info['analysis_cloud_number'])
                    P= Parity_transformation(Analysis_result_cps[q]['filter_sequence_label'][linecut])
                    P_collect[q]=P
                    flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps[q]['filter_sequence_label'][linecut])-1),len(Analysis_result_cps[q]['filter_sequence_label'][linecut]))[1:]
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    
                    f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                    for i in range(len(Process_data[q]['data'])):
                        P= Parity_transformation(Analysis_result_cps[q]['filter_sequence_label'][i])
                        result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])
                Gamma_p_collect[q]= Gamma_p
                fig5, Gamma_p_filter= Parity_switch_Welch_PSD_analysis_average(f_SD,SD,Delta_f01,Raw_data[q].add_kwargs[Min_Delta_f01],anal_info['Delta_f01_thres'],Gamma_p,single_exp_time=single_exp_time)
                fig6= ng_threshold_data_Timeflow_plot(Delta_f01,anal_info['Delta_f01_thres'],Raw_data[q].add_kwargs[Min_Delta_f01], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= hist_plot(np.array(Gamma_p_filter)/1000 ,xlabel=r"$\Gamma_{p}\ $[kHz]")
                fig8= cdf_plot(np.array(Gamma_p_filter)/1000 ,xlabel=r"$\Gamma_{p}\ $[kHz]")
                fig9= Gamma_p_timeflow_plot(Gamma_p, Delta_f01,Raw_data[q].add_kwargs[Min_Delta_f01],anal_info['Delta_f01_thres'] ,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 

                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Charge_parity_switching_1"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Charge_parity_switching_2"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Charge_parity_switching_3"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Charge_parity_switching_4"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Charge_parity_switching_5"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Charge_parity_switching_6"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Charge_parity_switching_7"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Charge_parity_switching_8"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Charge_parity_switching_9"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            fig10= Parity_Timeflow_2Q_plot(flow,P_collect[Q1],P_collect[Q2])
            fig11= Gamma_p_timeflow_2Q_plot (Gamma_p_collect[Q1],Gamma_p_collect[Q2],
                                             Analysis_result_ram[Q1]['Real_detune'],Raw_data[Q1].add_kwargs['Min_Delta_f01_Q1'],
                                             Analysis_result_ram[Q2]['Real_detune'],Raw_data[Q2].add_kwargs['Min_Delta_f01_Q2'],
                                             anal_info['Delta_f01_thres'] ,filter_on=True,
                                             Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 

        def Ac_stark_shift(self,Raw_data,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            linecut     = plot_info['linecut']
            fit_window_data_index= fit_info['fit_window_data_index']
            given_factors= fit_info['given_factors']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0],
                            label=[r"$f_{XY}\ $[GHz]",'Stark amp'+' [V]'],
                            title="Ac_Stark_shift_"+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            Ac_info= Ac_Stark_shift_analysis(Process_data['second_samples'],Analysis_result,X_eff=given_factors['X_eff'],fit_window_data_index=fit_window_data_index,)
            fig3,fig4,Ac_info = Ac_Stark_shift_fit_plot(Ac_info,
                                                        given_factors=given_factors,
                                                        target_average_photon_number=fit_info['target_average_photon_number'],
                                                        ro_output_att=fit_info['ro_output_att'])
            if Save:
                if id ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ac_stark_shift_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ac_stark_shift_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Ac_stark_shift_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Ac_stark_shift_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Ac_info    
            

        def Readout_pulse_shaping(self,Raw_data,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            linecut = plot_info['linecut']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['second_samples']*1e6,Process_data['first_samples']/1e9,Process_data['data'][0].transpose(),
                            label=[r"$t_{d}\ [\mu$s]",r"$f_{XY}\ $[GHz]"],
                            title="Readout_pulse_shaping_"+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            fig3= Readout_shaping_plot(Process_data['second_samples']*1e6,Analysis_result['data_fit'],fit_info['Photon_convert'],fit_info['Ac_info'],plot_info['log_scale'])
            if Save:
                if id ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_pulse_shaping_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_pulse_shaping_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_pulse_shaping_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)



        def Flux_crosstalk_two_tone(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            xlabel= "Source "+"Z"+Raw_data.add_kwargs['source_q'][1]+" [V]"
            ylabel= "Detect "+"Z"+Raw_data.add_kwargs['detect_q'][1]+" [V]"
            
            fig1= plot_flux_crosstalk(Process_data['first_samples'],Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                                        Analysis_result,label=[xlabel,ylabel],
                                        title="Flux crosstalk two tone "+Raw_data.meas_q,
                                        readout_qubit_info= plot_info['readout_qubit_info'],
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut = False,
                                        linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Flux_crosstalk_two_tone_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            return Analysis_result['fit']['m_fit']

        def Correlation_charge_parity_switching(self,Raw_data:Measurement_Master,Process_data,Analysis_result_ccp_mo,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            freeDu_idx = plot_info['freeDu_idx']
            times_idx = plot_info['times_idx']
            Delta_f01= Analysis_result_ram['Real_detune']
            fig1, data_idx= Detuning_threshold_data_Timeflow_plot(Delta_f01,anal_info['Delta_f01_thres'],Raw_data.add_kwargs['Min_Delta_f01'], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            data= Correlation_charge_parity_switching_filter_ng(Analysis_result_ccp_mo,
                                                                Delta_f01,
                                                                Raw_data.add_kwargs['Min_Delta_f01'],
                                                                anal_info['Delta_f01_thres'],)             
            M1= SQ_threshold_acquisition_error_filter(Process_data[times_idx]['M1'][freeDu_idx],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            M2= SQ_threshold_acquisition_error_filter(Process_data[times_idx]['M2'][freeDu_idx],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            def merge_threshold_results(M1:dict,M2:dict):
                merged = {}
                for key in M1.keys():
                    if key in ['used_data_I_g', 'used_data_Q_g', 
                            'used_data_I_e', 'used_data_Q_e',
                            'non_used_data_I', 'non_used_data_Q', 
                            'label']:
                        merged[key] = np.array(M1[key] + M2[key])
                    else:
                        merged[key] = np.array(M1[key])
                return merged
            M= merge_threshold_results(M1,M2)
            fig2,_= Filtered_single_shot_data_plot(M,central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Correlation_charge_parity_switching_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Correlation_charge_parity_switching_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return data


        def Correlation_charge_parity_switching_combined(self,result_list,anal_info,Save,Save_graph_path,id):
            fig1,fig2,fig3,fig4,fit_params_avg= Correlation_charge_parity_switching_average(result_list,
                                                                                            anal_info['ini_err_guess'],
                                                                                            anal_info['ini_rates_guess'],
                                                                                            anal_info['rate_lower_bound'],
                                                                                            anal_info['rate_upper_bound'],
                                                                                            anal_info['error_lower_bound'],
                                                                                            anal_info['error_upper_bound'])
            fig5= Transition_rates_plot(fit_params_avg)                
            if Save:
                if id[0]==None:
                    pass
                else:
                    separator=''
                    id= separator.join(id)
                    fig1.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Coherence_monitor_parity(self,Raw_data:Measurement_Master,
                                     Process_data,
                                     Analysis_result_t1,
                                     Analysis_result_cps,
                                     Analysis_result_ram1,
                                     Analysis_result_ram2,
                                     anal_info,
                                     Save,
                                     Save_graph_path,
                                     id):
            linecut=anal_info['linecut']
            loop=1
            single_exp_time= Raw_data.add_kwargs['single_exp_time']
            HMM_analysis_on= anal_info['HMM_analysis_on']
            SD,Gamma_p,P1_array,Collect_ss=[],[],[],[]

            fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[linecut],single_exp_time)
            P= Parity_transformation(Analysis_result_cps[linecut])

            for i in range(len(Process_data)):
                fit = Analysis_result_cps[i]['fit']
                Collect_ss.append(fit)
                P1_array.append(fit['error_pack']['Thermal'])

            fig3,fig4= Thermal_population_single_shot_plot(Process_data[linecut]['M1'][0],Collect_ss[linecut],y_scale='log')
            
            flow=np.linspace(0,(single_exp_time)*Raw_data.data_points,Raw_data.data_points+1)[1:]
            if HMM_analysis_on:
                fig5,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=True)
                fig6,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                f_SD= result['f']
            else:
                fig5= Parity_Timeflow_plot(flow,P)
                fig6,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                f_SD= result['f']
            

            for i in range(len(Analysis_result_cps)):
                if HMM_analysis_on:
                    P= Parity_transformation(Analysis_result_cps[i])
                    _,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=False)
                    _,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])
                else:
                    P= Parity_transformation(Analysis_result_cps[i])
                    _,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])

            T1= np.array(Analysis_result_t1['T1_us'])#!
            T2_ram1= np.array(Analysis_result_ram1['T2_us'])#!
            T2_1_ram2= np.array(Analysis_result_ram2['T2_1_us'])#!
            T2_2_ram2= np.array(Analysis_result_ram2['T2_2_us'])#!
            T_phi = 1/(1/T2_ram1-1/(2*T1))
            Delta_f01_ram1= np.array(Analysis_result_ram1['Real_detune'])#!
            Delta_f01_1_ram2= np.array(Analysis_result_ram2['Real_detune_1'])#!
            Delta_f01_2_ram2= np.array(Analysis_result_ram2['Real_detune_2'])#!
            delta_f01_bar= (Delta_f01_1_ram2+Delta_f01_2_ram2)/2#!

            max_delta_f01= anal_info['precise_max_delta_f01']
            def delta_f01_to_ng(delta_f01_data):
                        ratio = delta_f01_data / max_delta_f01
                        safe_ratio = np.clip(ratio, -1.0, 1.0)
                        return np.arccos(safe_ratio) / (2 * np.pi) 
            ng= delta_f01_to_ng(np.array(Delta_f01_ram1)) #!
            # ng= delta_f01_to_ng(np.array(Delta_f01_2_ram2-Delta_f01_1_ram2)/2) #!
            min_ng= delta_f01_to_ng(Raw_data.add_kwargs['Min_Delta_f01'])

            # for i in range(len(Gamma_p)):
            #     if Gamma_p[i]>1.5: #larger than XXHz
            #         Gamma_p[i]=(Gamma_p[i-1]+Gamma_p[i+1])/2
            #         T1[i]=(T1[i-1]+T1[i+1])/2
            #         T2_ram1[i]=(T2_ram1[i-1]+T2_ram1[i+1])/2
            #         T_phi[i]=(T_phi[i-1]+T_phi[i+1])/2
            #         ng[i]=(ng[i-1]+ng[i+1])/2
            #         P1_array[i]=(P1_array[i-1]+P1_array[i+1])/2
            #         delta_f01_bar[i]=(delta_f01_bar[i-1]+delta_f01_bar[i+1])/2
            fig7= hist_plot(np.array(Gamma_p) ,xlabel=r"$\Gamma_{p}\ $[Hz]")
            result_combined= dict(T1=T1,T2_ram1=T2_ram1,T_phi=T_phi,
                                  ng=ng,P1=P1_array,delta_f01_bar=delta_f01_bar,Gamma_p=Gamma_p)
                        


            fig8= Coherence_monitor_parity_plot(result_combined,f01=anal_info['f01'],
                                                Realtime=anal_info['Realtime'],
                                                total_exp_time=anal_info['total_exp_time'])
            fig9,fig10= Cross_correlation_parity_plot(result_combined)

            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_parity_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_parity_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_parity_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Coherence_monitor_parity_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Coherence_monitor_parity_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Coherence_monitor_parity_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Coherence_monitor_parity_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Coherence_monitor_parity_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Coherence_monitor_parity_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig10.savefig(Save_graph_path+"Coherence_monitor_parity_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def QND_fidelity(self,Raw_data,Processed_data,Analysis_result,Save,Save_graph_path,id):
            a1,a2= Processed_data['a1'],Processed_data['a2']
            b1,b2= Processed_data['b1'],Processed_data['b2']
            raw1,raw2= {'g':a1,'e':b1},{'g':a2,'e':b2}
            raw_list=[raw1,raw2]
            anal_list= [Analysis_result['First'],Analysis_result['Second']]
            for k in range(2):
                fig1= Single_shot_Rawdata_plot(raw_list[k])
                fig2,fig3= Qubit_state_single_shot_plot(anal_list[k])
                Direct_g=SQ_threshold_acquisition_statistic(data=raw_list[k]['g'],SQ_thres=dict(Ig=anal_list[k]['Ig'],Qg=anal_list[k]['Qg'],Ie=anal_list[k]['Ie'],Qe=anal_list[k]['Qe']))
                Direct_e=SQ_threshold_acquisition_statistic(data=raw_list[k]['e'],SQ_thres=dict(Ig=anal_list[k]['Ig'],Qg=anal_list[k]['Qg'],Ie=anal_list[k]['Ie'],Qe=anal_list[k]['Qe']))
                M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
                fig4= Plot_assignment_matrix_SQ(anal_list[k]['M'],Q=Raw_data['a'].meas_q,title='Single shot fitting')
                fig5= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data['a'].meas_q,title='Direct counting')
                fig6= Single_shot_2D_hist_plot(raw_list[k]['g']) 
                fig7= Single_shot_2D_hist_plot(raw_list[k]['e']) 
                show_args(anal_list[k]['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"QND_1Q_1_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"QND_1Q_2_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"QND_1Q_3_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"QND_1Q_4_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"QND_1Q_5_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"QND_1Q_6_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"QND_1Q_7_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
            fig8= Plot_QND_matrix_SQ(Analysis_result['Mix_data']['M1'],Q=Raw_data['a'].meas_q,Pre_state='|g>')
            fig9= Plot_QND_matrix_SQ(Analysis_result['Mix_data']['M2'],Q=Raw_data['a'].meas_q,Pre_state='|e>')
            if Save:
                if id==None:
                    pass
                else:
                    fig8.savefig(Save_graph_path+"QND_1Q_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"QND_1Q_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    
# %%
