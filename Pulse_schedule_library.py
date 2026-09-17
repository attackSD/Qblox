
from Hardware_setting import*
from Fit_library import*
from quantify_scheduler.operations.pulse_library import VoltageOffset
#%% Digital processing

def butter_lowpass(highcut, fs, order):
    sos= butter(order, highcut, fs=fs, btype='low',output='sos')
    return sos

def butter_lowpass_filter(data, highcut, fs, order):
    sos = butter_lowpass(highcut, fs, order=order)
    y = sosfiltfilt(sos, data)
    return y

def Trace_filtering(data:np.ndarray,fc:float):
    filter_data= butter_lowpass_filter(data,fc,1e9,20)
    return filter_data

def Digital_down_convert(IF_Idata:np.ndarray,IF_Qdata:np.ndarray,IF:float,time_array:np.ndarray):
    return IF_Idata*np.cos(2*np.pi*IF*time_array)-IF_Qdata*np.sin(2*np.pi*IF*time_array), IF_Qdata*np.cos(2*np.pi*IF*time_array)+IF_Idata*np.sin(2*np.pi*IF*time_array)
    # mixer phase shifter is -pi/2

#%% pulse library


def DRACHMA_two_state(amp,Du,kappa,chi_eff,port,clock):
    kappa = kappa * 2 * np.pi
    chi_eff  = chi_eff * 2 * np.pi  
    t = np.arange(0, Du, 1e-9) # pulse time
    photon_response = np.sin(np.pi * t / Du)**3 #photon number response
    dn_dt = np.gradient(photon_response, t) # The gradient of photon response
    d2n_dt2 = np.gradient(dn_dt, t) # The second gradient of photon response
    c1 = kappa**2/4 + chi_eff**2
    c2 = kappa 
    a_in = (c1*photon_response + c2*dn_dt + d2n_dt2)/kappa
    a_in = a_in / max(np.abs(a_in)) * amp

    DRACHMA = NumericalPulse(samples=a_in,t_samples=t,port= port,clock= clock,)

    return DRACHMA

def DRAG_pulse(amp,Du,alpha,Delta,phase,port,clock):
    sigma= Du/4
    tc= Du/2
    Delta= Delta*2*np.pi
    t= np.arange(0, Du, 1e-9)
    G= amp*np.exp(-0.5 *((t-tc)/sigma)**2)
    dG= -(t-tc)/(sigma**2)*G
    G_= G-1j*alpha*dG/Delta
    #G_detuned= G_*np.exp(1j*2*np.pi*delta_f*t)
    phase_factor = np.exp(1j * 2*np.pi*phase/360)
    G_p= G_* phase_factor

    DRAG = NumericalPulse(samples=G_p,t_samples=t,port=port, clock=clock)

    return DRAG

def Smooth_square_pulse(amp,Du,port,clock,beta=5,tau_edge=8e-9):
    t = np.arange(0, Du, 1e-9)
    tc = Du/2
    t_rise = tc-(Du/2 - tau_edge)
    t_fall = tc+(Du/2 - tau_edge)
    tanh_rise = np.tanh(beta*(t-t_rise)/tau_edge)
    tanh_fall = np.tanh(beta*(t-t_fall)/tau_edge)
    Sm = 0.5 * amp * (tanh_rise - tanh_fall)

    Sm_pulse = NumericalPulse(samples=Sm.tolist(), t_samples=t.tolist(), port=port, clock=clock)
    return Sm_pulse

def add_Smooth_square_pulse(sche,amp,Du,port,clock,rel_time=0,ref_op=None,ref_pt="start",pulse_shape_info=None):
    """Add a Smooth Square pulse without expanding a long plateau to samples.

    The legacy ``Smooth_square_pulse`` represents every nanosecond of the
    waveform as a NumericalPulse.  Qblox sequencers limit the total waveform
    table to 16384 samples, so a long AC-Stark pulse (for example 100 us) cannot
    be uploaded.  This helper preserves the same tanh edges with two short
    numerical waveforms.  The long plateau is held by Qblox DC voltage-offset
    instructions, so it does not occupy the AWG waveform table.

    It returns the rising-edge operation, which is the reference for an
    acquisition aligned to the pulse start.
    """
    if pulse_shape_info is None:
        pulse_shape_info = {}
    beta = float(pulse_shape_info.get('beta',5))
    tau_edge = float(pulse_shape_info.get('tau_edge',8e-9))
    sample_time = 1e-9
    Du = float(Du)
    if Du <= 0:
        raise ValueError('Smooth_Square duration must be positive.')
    if beta <= 0 or tau_edge <= 0:
        raise ValueError('Smooth_Square beta and tau_edge must be positive.')

    min_square_duration = 4*sample_time

    # For short pulses, retain the original waveform exactly. Its sample count
    # is small, and there is no hardware-valid plateau to split out.
    if Du <= 4*tau_edge+min_square_duration:
        operation = Smooth_square_pulse(amp,Du,port,clock,beta=beta,tau_edge=tau_edge)
        return sche.add(operation,rel_time=rel_time,ref_op=ref_op,ref_pt=ref_pt)

    edge_time = np.arange(0,2*tau_edge,sample_time)
    rise_samples = 0.5*amp*(np.tanh(beta*(edge_time-tau_edge)/tau_edge)+1)
    fall_samples = 0.5*amp*(1-np.tanh(beta*(edge_time-tau_edge)/tau_edge))
    plateau_duration = Du-4*tau_edge

    rise = sche.add(NumericalPulse(samples=rise_samples.tolist(),
                                   t_samples=edge_time.tolist(),port=port,clock=clock),
                    rel_time=rel_time,ref_op=ref_op,ref_pt=ref_pt)

    # A long SquarePulse is also expanded into the Qblox AWG waveform table.
    # In contrast, VoltageOffset changes the output level and uses sequencer
    # instructions plus a wait, so the plateau duration adds no waveform
    # samples.  Keep the on/off operations explicit: this guarantees that the
    # output returns to zero before the falling edge and after the schedule.
    offset_on = sche.add(VoltageOffset(offset_path_I=amp,offset_path_Q=0.0,
                                       port=port,clock=clock),
                         ref_op=rise,ref_pt="end")
    plateau = sche.add(IdlePulse(duration=plateau_duration),
                       ref_op=offset_on,ref_pt="start")
    offset_off = sche.add(VoltageOffset(offset_path_I=0.0,offset_path_Q=0.0,
                                        port=port,clock=clock),
                          ref_op=plateau,ref_pt="end")
    sche.add(NumericalPulse(samples=fall_samples.tolist(),
                            t_samples=edge_time.tolist(),port=port,clock=clock),
              ref_op=offset_off,ref_pt="start")
    return rise

def Spec_pulse(sche,amp,Du,q):
    return sche.add(SquarePulse(duration=Du,amp=amp, port=q+":mw", clock=q+".01"))


_STARK_PULSE_TYPES = {"Square", "Smooth_Square", "Gaussian", "DRACHMA"}


def resolve_stark_pulse_shape(
    default_pulse_type: str,
    default_shape_info: dict,
    requested_pulse_type: str | None = None,
    requested_shape_info: dict | None = None,
) -> tuple[str, dict]:
    """Resolve the waveform of the leading Stark/readout-drive pulse only."""
    pulse_type = default_pulse_type if requested_pulse_type is None else requested_pulse_type
    if pulse_type not in _STARK_PULSE_TYPES:
        raise ValueError(
            f"Unsupported Stark pulse type {pulse_type!r}. "
            f"Choose one of {sorted(_STARK_PULSE_TYPES)}."
        )

    shape_info = default_shape_info if requested_shape_info is None else requested_shape_info
    if pulse_type == "DRACHMA" and not {"kl", "X_eff"}.issubset(shape_info):
        raise ValueError("DRACHMA Stark pulse requires 'kl' and 'X_eff' in Stark_pulse_shape_info.")
    return pulse_type, shape_info


def Stark_pulse(sche,amp,Du,q,ref_pulse_sche,freeDu,pulse_type='Square',pulse_shape_info={}):
    delay_c= -Du-freeDu
    if pulse_type=='Square':
       return sche.add(SquarePulse(duration=Du,amp=amp,port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="start",)
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="start",)
    elif pulse_type=='DRACHMA':
        return sche.add(DRACHMA_two_state(amp,Du,pulse_shape_info['kl'],pulse_shape_info['X_eff'], port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="start",)
    elif pulse_type=='Smooth_Square':
        return add_Smooth_square_pulse(sche,amp,Du,port=q+":res",clock=q+".ro",rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="start",pulse_shape_info=pulse_shape_info)
    else:
        raise TypeError ('Pulse_shape name error')

def Stark_pulse_2(sche,amp,Du,q,ref_pulse_sche,free_Du,pulse_type='Square',pulse_shape_info={}):
    delay_c= free_Du
    if pulse_type=='Square':
       return sche.add(SquarePulse(duration=Du,amp=amp,port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="end",)
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="end",)
    elif pulse_type=='DRACHMA':
        return sche.add(DRACHMA_two_state(amp,Du,pulse_shape_info['kl'],pulse_shape_info['X_eff'], port=q+":res",clock=q+".ro"),rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="end",)
    elif pulse_type=='Smooth_Square':
        return add_Smooth_square_pulse(sche,amp,Du,port=q+":res",clock=q+".ro",rel_time=delay_c,ref_op=ref_pulse_sche,ref_pt="end",pulse_shape_info=pulse_shape_info)
    else:
        raise TypeError ('Pulse_shape name error')
    
def Second_readout_pulse(sche,R_amp,R_duration,q,powerDep,pulse_type='Square',pulse_shape_info={}):
    if powerDep is True:
        amp= R_amp
    else:    
        amp= R_amp[q]
    Du= R_duration[q]

    if pulse_type=='Square':
       return sche.add(SquarePulse(amp=amp,duration=Du,port=q+":res",clock=q+".ro",))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":res",clock=q+".ro"))
    elif pulse_type=='DRACHMA':
        return sche.add(DRACHMA_two_state(amp,Du,pulse_shape_info['kl'],pulse_shape_info['X_eff'], port=q+":res",clock=q+".ro"))
    elif pulse_type=='Smooth_Square':
        return sche.add(Smooth_square_pulse(amp,Du, port=q+":res",clock=q+".ro"))
    else:
        raise TypeError ('Pulse_shape name error')


def X_theta(sche,amp,Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    if Du!=0:
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,Du,pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"))
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":mw", clock=q+".01"))
        else:
            raise TypeError ('Pulse_shape name error')
    else: pass

def Y_theta(sche,amp,Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    if Du!=0:
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,Du,pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".01"))
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=90, port=q+":mw", clock=q+".01"))
        else:
            raise TypeError ('Pulse_shape name error')
    else: pass

def X_theta_12(sche,amp,Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    if Du!=0:
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,Du,pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".12"))
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":mw", clock=q+".12"))
        else:
            raise TypeError ('Pulse_shape name error')
    else: pass

def Y_theta_12(sche,amp,Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    if Du!=0:
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,Du,pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".12"))
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=90, port=q+":mw", clock=q+".12"))
        else:
            raise TypeError ('Pulse_shape name error')
    else: pass

def Z(sche,Z_amp,Du,q,ref_pulse_sche,freeDu):
    if Du!=0 and Du>0:
        delay_z= -Du-freeDu
        return sche.add(SquarePulse(duration= Du,amp=Z_amp, port=q+":fl", clock="cl0.baseband"),rel_time=delay_z,ref_op=ref_pulse_sche,ref_pt="start",)
    else: pass

def Z_overlap(sche,Z_amp,Du,q,ref_pulse_sche):
    if Du!=0 and Du>0:
        return sche.add(SquarePulse(duration= Du,amp=Z_amp, port=q+":fl", clock="cl0.baseband"),rel_time=0,ref_op=ref_pulse_sche,ref_pt="start",)
    else: pass

def Z_ramp(sche,Z_amp,Du,q):
    if Du!=0 and Du>0:
        return sche.add(RampPulse(amp=Z_amp, duration= Du, offset= -0.06,port= q+":fl",clock= "cl0.baseband",))
        #return sche.add(RampPulse(amp=Z_amp, duration= Du,port= q+":fl",clock= "cl0.baseband",))
    else: pass

def Z_predistort(sche,t_samples,Z_samples,q,ref_pulse_sche,freeDu):
    Du= max(t_samples)
    if Du!=0 and Du>0:
        delay_z= -Du-freeDu
        return sche.add(NumericalPulse(samples=Z_samples,t_samples=t_samples, port=q+":fl", clock="cl0.baseband"),rel_time=delay_z,ref_op=ref_pulse_sche,ref_pt="start",)
    else: pass

def X_pi_2_p(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= pi_amp[q]/2
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=0, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')
    
def Y_pi_2_p(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= pi_amp[q]/2
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=90, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')

def X_pi_p(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={},align_with_other_XY=False,align_target=None,rel_time=0):
    amp= pi_amp[q]
    if align_with_other_XY==False:
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"), rel_time=rel_time)
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=0, port=q+":mw", clock=q+".01"), rel_time=rel_time)
        else:
            raise TypeError ('Pulse_shape name error')
    else:
        ref_pulse_sche= align_target
        if pulse_type=='DRAG':
            return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"), rel_time=rel_time,ref_op=ref_pulse_sche,ref_pt="start")
        elif pulse_type=='Gaussian':
            return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=0, port=q+":mw", clock=q+".01"), rel_time=rel_time,ref_op=ref_pulse_sche,ref_pt="start")
        else:
            raise TypeError ('Pulse_shape name error')

def X_pi_p_12(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= pi_amp[q]
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".12"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=90, port=q+":mw", clock=q+".12"))
    else:
        raise TypeError ('Pulse_shape name error')
    
def Y_pi_p(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= pi_amp[q]
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=90, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')

def X_pi_2_m(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= -pi_amp[q]/2
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=0, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')

def Y_pi_2_m(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= -pi_amp[q]/2
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=90, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')

def X_pi_m(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= -pi_amp[q]
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],0, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=0, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')

def Y_pi_m(sche,pi_amp,pi_Du,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= -pi_amp[q]
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],90, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=90, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')


def Readout(sche,q,R_amp,R_duration,powerDep=False,pulse_type='Smooth_Square',pulse_shape_info={},compact_smooth_square=False):
    if powerDep is True:
        amp= R_amp
        Du= R_duration[q]
    else:    
        amp= R_amp[q]
        Du= R_duration[q]
    if pulse_type=='Square':
       return sche.add(SquarePulse(amp=amp,duration=Du,port=q+":res",clock=q+".ro",))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":res",clock=q+".ro"))
    elif pulse_type=='DRACHMA':
        return sche.add(DRACHMA_two_state(amp,Du,pulse_shape_info['kl'],pulse_shape_info['X_eff'], port=q+":res",clock=q+".ro"))
    elif pulse_type=='Smooth_Square':
        if compact_smooth_square:
            return add_Smooth_square_pulse(sche,amp,Du,port=q+":res",clock=q+".ro",pulse_shape_info=pulse_shape_info)
        return sche.add(Smooth_square_pulse(amp,Du, port=q+":res",clock=q+".ro"))
    else:
        raise TypeError ('Pulse_shape name error')


def Multi_Readout(sche,q,ref_pulse_sche,R_amp,R_duration,powerDep=False,pulse_type='Smooth_Square',pulse_shape_info={}):
    if powerDep is True:
        amp= R_amp
        Du= R_duration[q]
    else:    
        amp= R_amp[q]
        Du= R_duration[q]
    if pulse_type=='Square':
       return sche.add(SquarePulse(amp=amp,duration=Du,port=q+":res",clock=q+".ro",),ref_pt="start",ref_op=ref_pulse_sche,)
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= Du, phase=0, port=q+":res",clock=q+".ro"),ref_pt="start",ref_op=ref_pulse_sche,)
    elif pulse_type=='DRACHMA':
        return sche.add(DRACHMA_two_state(amp,Du,pulse_shape_info['kl'],pulse_shape_info['X_eff'], port=q+":res",clock=q+".ro"),ref_pt="start",ref_op=ref_pulse_sche,)
    elif pulse_type=='Smooth_Square':
        return sche.add(Smooth_square_pulse(amp,Du, port=q+":res",clock=q+".ro"),ref_pt="start",ref_op=ref_pulse_sche,)
    else:
        raise TypeError ('Pulse_shape name error')


def Integration(sche,q,R_inte_delay,R_inte_duration,ref_pulse_sche,acq_index,acq_channel,single_shot:bool=False,get_trace:bool=False,trace_recordlength:float=5*1e-6):
    if single_shot== False:
        bin_mode=BinMode.AVERAGE
    else: bin_mode=BinMode.APPEND
    # Trace acquisition does not support APPEND bin mode !!!
    if get_trace==False:
        return sche.add(SSBIntegrationComplex(
                        duration=R_inte_duration[q],
                        port=q+":res",
                        clock=q+".ro",
                        acq_index=acq_index,
                        acq_channel=acq_channel,
                        bin_mode=bin_mode,
                        ),rel_time=R_inte_delay[q]
                        ,ref_op=ref_pulse_sche,ref_pt="start")
    else:  
        return sche.add(Trace(
                        duration=trace_recordlength,
                        port=q+":res",
                        clock=q+".ro",
                        acq_index=acq_index,
                        acq_channel=acq_channel,
                        bin_mode=BinMode.AVERAGE,
                        ),rel_time=R_inte_delay[q]
                        ,ref_op=ref_pulse_sche,ref_pt="start")


def Threshold_acquisition(sche,q,Exper_config_input,R_inte_delay,R_inte_duration,ref_pulse_sche,acq_index,acq_channel):
        qubit= Exper_config_input.device.get_element(q)
        return sche.add(ThresholdedAcquisition(
                        duration=R_inte_duration[q],
                        port=q+":res",
                        clock=q+".ro",
                        acq_index=acq_index,
                        acq_channel=acq_channel,
                        bin_mode=BinMode.APPEND,
                        acq_rotation= qubit.measure.acq_rotation(),
                        acq_threshold= qubit.measure.acq_threshold(),
                        ),rel_time=R_inte_delay[q]
                        ,ref_op=ref_pulse_sche,ref_pt="start")

def ConditionalReset(q,Exper_config_input,idle_time_reset,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_inte_duration,acq_index,acq_channel,pulse_type_xy='Gaussian',pulse_shape_info_xy={},pulse_type_r='Smooth_Square',pulse_shape_info_r={}):
    sched = Schedule("ConditionalReset")
    qubit= Exper_config_input.device.get_element(q)
    # Keep feedback acquisition on a separate port-clock alias.  This backend
    # cannot mix ThresholdedAcquisition with the final SSBIntegrationComplex
    # acquisition on the same q.ro sequencer. The alias uses the same readout
    # frequency as q.ro.
    sched.add_resource(ClockResource(q+".extral", freq=qubit.clock_freqs.readout()))
    #sched.add(IdlePulse(duration=idle_time_reset))
    if pulse_type_r=='Square':
       spec_pulse = sched.add(SquarePulse(amp=R_amp[q],duration=R_duration[q],port=q+":res",clock=q+".extral",))
    elif pulse_type_r=='Gaussian':
        spec_pulse = sched.add(GaussPulse(G_amp=R_amp[q],duration= R_duration[q], phase=0, port=q+":res",clock=q+".extral"))
    elif pulse_type_r=='DRACHMA':
        spec_pulse = sched.add(DRACHMA_two_state(R_amp[q],R_duration[q],pulse_shape_info_r['kl'],pulse_shape_info_r['X_eff'], port=q+":res",clock=q+".extral"))
    elif pulse_type_r=='Smooth_Square':
        spec_pulse = sched.add(Smooth_square_pulse(R_amp[q],R_duration[q], port=q+":res",clock=q+".extral"))
    else:
        raise TypeError ('Pulse_shape name error')

    sched.add(ThresholdedAcquisition(
                duration=R_inte_duration[q],
                port=q+":res",
                clock=q+".extral",
                acq_index=acq_index,
                acq_channel=acq_channel,
                bin_mode=BinMode.APPEND,
                acq_rotation= qubit.measure.acq_rotation(),
                acq_threshold= qubit.measure.acq_threshold(),
                feedback_trigger_label=q,
                ),rel_time=R_inte_delay[q]
                ,ref_op=spec_pulse,ref_pt="start")
    subsched = Schedule("conditional X")
    X_pi_p(subsched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy,pulse_shape_info=pulse_shape_info_xy)
    sched.add(ConditionalOperation(body=subsched, qubit_name=q),rel_time=(idle_time_reset-R_inte_delay[q]),) #TRIGGER_DELAY
    sched.add(IdlePulse(duration=4*1e-9))
    #sched.add(IdlePulse(duration=idle_time_reset))
    return sched    

def Z_overlap_compensate(sche,target_q,Z_amp,Compensated_Z_dict,Z_duration,ref_pulse,Exper_config_input):
    i_z= np.where(np.isclose(Compensated_Z_dict[target_q], Z_amp, atol=1e-8))[0][0] 
    for i in Exper_config_input.meas_device['qubit']:
        if i!=target_q:
            Z_overlap(sche,Compensated_Z_dict[i][i_z],Z_duration,i,ref_pulse)
        else:
            pass
    if Exper_config_input.meas_device['coupler']!=[]:
        for i in Exper_config_input.meas_device['coupler']:
            if i!=target_q: 
                Z_overlap(sche,Compensated_Z_dict[i][i_z],Z_duration,i,ref_pulse)
            else:
                pass


def Z_compensate(sche,target_q,Z_amp,Compensated_Z_dict,Z_duration,ref_pulse,Exper_config_input,freeDu):
    i_z= np.where(np.isclose(Compensated_Z_dict[target_q], Z_amp, atol=1e-8))[0][0] 
    Zq_delay_revised= Exper_config_input.Zq_data.Zq_delay 
    Zc_delay_revised= Exper_config_input.Zc_data.Zc_delay
    for i in Exper_config_input.meas_device['qubit']:
        if i!=target_q:
            Z(sche,Compensated_Z_dict[i][i_z],Z_duration,i,ref_pulse,freeDu-Zq_delay_revised[i])
        else:
            pass
    if Exper_config_input.meas_device['coupler']!=[]:
        for i in Exper_config_input.meas_device['coupler']:
            if i!=target_q: 
                Z(sche,Compensated_Z_dict[i][i_z],Z_duration,i,ref_pulse,freeDu-Zc_delay_revised[i])
            else:
                pass

def X_pi_2_p_virtual_Z(sche,pi_amp,pi_Du,phase,q,pulse_type='Gaussian',pulse_shape_info={}):
    amp= pi_amp[q]/2
    if pulse_type=='DRAG':
        return sche.add(DRAG_pulse(amp,pi_Du[q],pulse_shape_info['alpha'],pulse_shape_info['Delta'],phase, port=q+":mw", clock=q+".01"))
    elif pulse_type=='Gaussian':
        return sche.add(GaussPulse(G_amp=amp,duration= pi_Du[q], phase=phase, port=q+":mw", clock=q+".01"))
    else:
        raise TypeError ('Pulse_shape name error')
    
def pulse_preview(quantum_device:QuantumDevice,sche_func:Schedule, sche_kwargs:dict, **kwargs):
    import plotly.io as pio
    pio.renderers.default='browser'
    device_compiler = SerialCompiler("Device compiler", quantum_device)
    comp_sched = device_compiler.compile(
        sche_func(**sche_kwargs)
    )
    comp_sched.plot_pulse_diagram(plot_backend="plotly",**kwargs).show() 
    
    
#%% schedule function


def One_tone_sche(
    frequencies: np.ndarray,
    q:str,
    R_amp:any,
    Exper_config_input:any,
    powerDep:bool,
    repetitions:int=1,    
) -> Schedule:
    
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r,pulse_shape_info_r= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]

    sched = Schedule("One tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+ ".ro", freq=frequencies.flat[0]))
    
    for acq_idx, freq in enumerate(frequencies):
        
        sched.add(SetClockFrequency(clock= q+ ".ro", clock_freq_new=freq))
        sched.add(Reset(q))
        sched.add(IdlePulse(duration=5000*1e-9), label=f"buffer {acq_idx}")
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=powerDep,pulse_type=pulse_type_r,pulse_shape_info=pulse_shape_info_r)
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
    return sched

def One_tone_Z_sche(
    frequencies: np.ndarray,
    Z_amp:any,
    target_q:str,
    meas_q:str,
    R_amp:any,
    Exper_config_input:any,
    powerDep:bool,
    Compensated_Z_dict:dict,
    repetitions:int=1,    
) -> Schedule:
    
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[meas_q],Exper_config_input.Readout_data.pulse_shape_info[meas_q]

    sched = Schedule("One tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=meas_q+ ".ro", freq=frequencies.flat[0]))
    
    for acq_idx, freq in enumerate(frequencies):
        
        sched.add(SetClockFrequency(clock= meas_q+ ".ro", clock_freq_new=freq))
        sched.add(Reset(meas_q))
        sched.add(IdlePulse(duration=5000*1e-9), label=f"buffer {acq_idx}")
        spec_pulse = Readout(sched,meas_q,R_amp,R_duration,powerDep=powerDep,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        Z_ref= Z_overlap(sched,Z_amp,R_duration[meas_q],target_q,spec_pulse)
        
        Z_overlap_compensate(sched,target_q,Z_amp,Compensated_Z_dict,R_duration[meas_q],Z_ref,Exper_config_input)

        Integration(sched,meas_q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
    return sched

def Two_tone_sche(
    frequencies: np.ndarray,
    q:str,
    spec_amp:float,
    spec_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Two tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+".01", clock_freq_new=freq))
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))

        Spec_pulse(sched,spec_amp,spec_Du,q)

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched


def Z_gate_two_tone_sche(
    frequencies: np.ndarray,
    q:str,
    Z_amp:any,
    spec_amp:float,
    spec_Du:float,
    Exper_config_input:any,
    Compensated_Z_dict:dict,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]

    sched = Schedule("Two tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+".01", clock_freq_new=freq))
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))

        Spec_pulse(sched,spec_amp,spec_Du,q)

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        
        Z(sched,Z_amp,spec_Du,q,spec_pulse,-Z_delay_revised[q])

        Z_compensate(sched,q,Z_amp,Compensated_Z_dict,spec_Du,spec_pulse,Exper_config_input,0)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched

def Z_gate_two_tone_coupler_sche(
    frequencies: np.ndarray,
    Z_target_q:str,
    XY_target_q:str,
    meas_q:str,
    Z_amp:any,
    spec_amp:float,
    spec_Du:float,
    Z_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[meas_q],Exper_config_input.Readout_data.pulse_shape_info[meas_q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[meas_q],Exper_config_input.XY_data.pulse_shape_info[meas_q] 

    sched = Schedule("Two tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=meas_q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= meas_q+".01", clock_freq_new=freq))
        
        if Active_reset:
            sched.add(ConditionalReset(meas_q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(meas_q))

        Spec_pulse(sched,spec_amp,spec_Du,XY_target_q)

        sched.add(IdlePulse(duration=100*1e-9))

        Z_ramp(sched,Z_amp,Z_Du,Z_target_q)

        sched.add(IdlePulse(duration=100*1e-9))

        spec_pulse = Readout(sched,meas_q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        
        Integration(sched,meas_q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[meas_q]))
    return sched


def iSwap_avoided_crossing_sche(
    frequencies: np.ndarray,
    q:str,
    sweep_bias_q:str,
    Z_amp:any,
    spec_amp:float,
    spec_Du:float,
    Exper_config_input:any,
    Compensated_Z_dict:dict,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay  
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("iSwap_avoided_crossing_sche",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):

        sched.add(SetClockFrequency(clock= q+ ".01", clock_freq_new=freq))
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))

        Spec_pulse(sched,spec_amp,spec_Du,q)

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,spec_Du,sweep_bias_q,spec_pulse,-Z_delay_revised[q])

        Z_compensate(sched,sweep_bias_q,Z_amp,Compensated_Z_dict,spec_Du,spec_pulse,Exper_config_input,0)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched

def CZ_avoided_crossing_sche(
    frequencies: np.ndarray,
    q:str,
    target_XY2:str,
    target_Z1:str,
    target_Z2:str,
    target_Zc:str,
    Z1_amp:any,
    Z2_amp:any,
    Zc_amp:any,
    spec_amp:float,
    spec_Du:float,
    R_amp: dict,
    R_duration: dict,
    R_integration:dict,
    R_inte_delay:dict,
    Z_on_off:dict,
    repetitions:int=1,    
) -> Schedule:
    
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay

    sched = Schedule("CZ_avoided_crossing_sche",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+ ".01", clock_freq_new=freq))
        sched.add(Reset(q))
        sched.add(IdlePulse(duration=5000*1e-9), label=f"buffer {acq_idx}")
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        Spec_pulse(sched,spec_amp,spec_Du,q,spec_pulse,0)
        Spec_pulse(sched,spec_amp,spec_Du,target_XY2,spec_pulse,0)

        if Z_on_off['Z1_on_off']== True:
            Z(sched,Z1_amp,spec_Du,target_Z1,spec_pulse,freeDu=-Z_delay_revised[target_Z1])
        else:
            None
        if Z_on_off['Z2_on_off']== True:
            Z(sched,Z2_amp,spec_Du,target_Z2,spec_pulse,freeDu=-Z_delay_revised[target_Z2])
        else:
            None    
        if Z_on_off['Zc_on_off']== True:
            Z(sched,Zc_amp,spec_Du,target_Zc,spec_pulse,freeDu=-Z_delay_revised[target_Zc])
        else:
            None
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
    return sched


def Flux_crosstalk_two_tone_sche(
    source_q:str,
    detect_q:str,
    Z_source_q_amp:any,
    Z_detect_q_amp:any,
    New_fxy:float,
    spec_amp:float,
    spec_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,       
) -> Schedule:
    sched = Schedule("Flux_crosstalk_two_tone",repetitions=repetitions)
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[detect_q],Exper_config_input.Readout_data.pulse_shape_info[detect_q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[detect_q],Exper_config_input.XY_data.pulse_shape_info[detect_q]
    
    buffer_time= 40*1e-9

    sched.add(SetClockFrequency(clock=detect_q+ ".01", clock_freq_new= New_fxy))
    for acq_idx,Z_source_q_amp_s in enumerate(Z_source_q_amp):
        if Active_reset:
            sched.add(ConditionalReset(detect_q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given),)
        else:
            sched.add(Reset(detect_q))
        Spec_pulse(sched,spec_amp,spec_Du,detect_q)
        sched.add(IdlePulse(duration=buffer_time))
        spec_pulse = Readout(sched,detect_q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        Z(sched,Z_detect_q_amp,spec_Du,detect_q,spec_pulse,-Z_delay_revised[detect_q]+buffer_time)
        Z(sched,Z_source_q_amp_s,spec_Du,source_q,spec_pulse,-Z_delay_revised[source_q]+buffer_time)
        Integration(sched,detect_q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[detect_q]))
    return sched

def Two_tone_powerDep_sche(
    frequencies: np.ndarray,
    q:str,
    spec_amp:any,
    spec_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Two tone spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+".01", clock_freq_new=freq))
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))

        Spec_pulse(sched,spec_amp,spec_Du,q)

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
     
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched


def Ac_stark_sche(
    frequencies: np.ndarray,
    q:str,
    Stark_amp:any,
    spec_amp:float,
    spec_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,    
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Ac-Stark shift",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    ring_down= Active_reset_buffer_time
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+ ".01", clock_freq_new=freq))
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        Spec_pulse(sched,spec_amp,spec_Du,q)
        sched.add(IdlePulse(duration=ring_down))
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        Stark_pulse(sched,Stark_amp,spec_Du,q,spec_pulse,ring_down,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched


def Readout_pulse_shaping_sche(
    pi_pulse_delay:float,
    Stark_amp:float,
    Stark_Du:float,
    ring_down:float,
    frequencies: np.ndarray,
    q:str,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    Stark_pulse_type: str | None = None,
    Stark_pulse_shape_info: dict | None = None,
    repetitions:int=1,    
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    pulse_type_stark, pulse_shape_info_stark = resolve_stark_pulse_shape(
        default_pulse_type=pulse_type_r_given,
        default_shape_info=pulse_shape_info_r_given,
        requested_pulse_type=Stark_pulse_type,
        requested_shape_info=Stark_pulse_shape_info,
    )
    
    sched = Schedule("Readout_pulse_shaping",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+".01", freq=frequencies.flat[0]))
    ring_down= Active_reset_buffer_time
    for acq_idx, freq in enumerate(frequencies):
        sched.add(SetClockFrequency(clock= q+ ".01", clock_freq_new=freq))
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        if pi_pulse_delay<0:
            # Keep all pulses at non-negative absolute times. The later
            # X_pi_p is intentionally back-aligned to the target pulse.
            sched.add(IdlePulse(duration=abs(pi_pulse_delay)))
            delay_space= abs(pi_pulse_delay)
        else:
            delay_space=0
        sched.add(IdlePulse(duration=delay_space+Stark_Du+ring_down))
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given,compact_smooth_square=True)
        S= Stark_pulse(sched,Stark_amp,Stark_Du,q,spec_pulse,ring_down,pulse_type=pulse_type_stark,pulse_shape_info=pulse_shape_info_stark)
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given,align_with_other_XY=True,align_target=S,rel_time=pi_pulse_delay)
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched


def Qubit_state_SS_heterodyne_spec_sched_nco(
    frequency: any,
    q:str,
    ini_state:str,
    R_amp_given: any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    powerDep:bool,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    

    sched = Schedule("One tone qubit-state spectroscopy (NCO sweep)",repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+ ".ro", freq=frequency.flat[0]))
 
    for acq_idx, freq in enumerate(frequency):

        sched.add(SetClockFrequency(clock= q+ ".ro", clock_freq_new=freq))

        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))

        if ini_state=='e': 
            X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        else: None

        spec_pulse = Readout(sched,q,R_amp_given,R_duration,powerDep=powerDep,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Rabi_sche(
    q:str,
    XY_amp: any,
    XY_duration:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    XY_theta:str,
    repetitions:int=1,
) -> Schedule:

    sched = Schedule('Rabi',repetitions=repetitions)
    amps = np.asarray(XY_amp)
    amps = amps.reshape(amps.shape or (1,))
    durations = np.asarray(XY_duration)
    durations = durations.reshape(durations.shape or (1,))

    Para_XY_amp =amps
    Para_XY_Du = XY_duration*np.ones(np.shape(amps))  

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    for acq_idx, (amp, duration) in enumerate(zip(Para_XY_amp,Para_XY_Du)):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        if XY_theta== 'X_theta':
            X_theta(sched,amp,duration,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif XY_theta== 'Y_theta':
            Y_theta(sched,amp,duration,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        else: raise KeyError ('Typing error: XY_theta')

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
    
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched

def f_Rabi_sche(
    q:str,
    XY_amp: any,
    XY_duration:any,
    pi_01_amp:dict,
    pi_01_Du:dict,
    R_amp: dict,
    R_duration: dict,
    R_integration:dict,
    R_inte_delay:dict,
    XY_theta:str,
    repetitions:int=1,
) -> Schedule:

    sched = Schedule('f_Rabi',repetitions=repetitions)
    amps = np.asarray(XY_amp)
    amps = amps.reshape(amps.shape or (1,))
    durations = np.asarray(XY_duration)
    durations = durations.reshape(durations.shape or (1,))

    Para_XY_amp =amps
    Para_XY_Du = XY_duration*np.ones(np.shape(amps))   
    
    for acq_idx, (amp, duration) in enumerate(zip(Para_XY_amp,Para_XY_Du)):
        
        sched.add(Reset(q))
        
        sched.add(IdlePulse(duration=5000*1e-9), label=f"buffer {acq_idx}")
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        if XY_theta== 'X_theta':
            X_pi_p(sched,pi_01_amp,pi_01_Du,q,spec_pulse,pulse_type=pulse_type_xy, pulse_shape_info=pulse_shape_info_xy)
            X_theta_12(sched,amp,duration,q,spec_pulse,pulse_type=pulse_type_xy, pulse_shape_info=pulse_shape_info_xy)
        elif XY_theta== 'Y_theta':
            X_pi_p(sched,pi_01_amp,pi_01_Du,q,spec_pulse,pulse_type=pulse_type_xy, pulse_shape_info=pulse_shape_info_xy)
            Y_theta_12(sched,amp,duration,q,spec_pulse,pulse_type=pulse_type_xy, pulse_shape_info=pulse_shape_info_xy)
        else: raise KeyError ('Typing error: XY_theta')
       
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
    
    return sched

def Zgate_Rabi_sche(
    q:str,
    XY_amp: any,
    XY_duration:any,
    Z_amp:any,
    R_amp: dict,
    R_duration: dict,
    R_integration:dict,
    R_inte_delay:dict,
    XY_theta:str,
    Rabi_type:str,
    repetitions:int=1,
) -> Schedule:

    sched = Schedule('Zgate_'+Rabi_type,repetitions=repetitions)
    amps = np.asarray(XY_amp)
    amps = amps.reshape(amps.shape or (1,))
    durations = np.asarray(XY_duration)
    durations = durations.reshape(durations.shape or (1,))
    
    if Rabi_type=='TimeRabi':
       Para_XY_amp= amps*np.ones(np.shape(durations))
       Para_XY_Du= durations
       
    elif Rabi_type=='PowerRabi':
        Para_XY_amp =amps
        Para_XY_Du = XY_duration*np.ones(np.shape(amps))   
    else: raise KeyError ('Typing error: Rabi_type')
    
    
    for acq_idx, (amp, duration) in enumerate(zip(Para_XY_amp,Para_XY_Du)):
        
        
        sched.add(Reset(q))
        
        sched.add(IdlePulse(duration=5000*1e-9), label=f"buffer {acq_idx}")
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        if XY_theta== 'X_theta':
            X_theta(sched,amp,duration,q,spec_pulse,freeDu=0)
        elif XY_theta== 'Y_theta':
            Y_theta(sched,amp,duration,q,spec_pulse,freeDu=0)
        else: raise KeyError ('Typing error: XY_theta')
        
        Z(sched,Z_amp,duration,q,spec_pulse,0)
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
    
    return sched

def T1_sche(
    q:str,
    freeduration:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("T1", repetitions=repetitions)
    
    for acq_idx, freeDu in enumerate(freeduration):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
        sched.add(IdlePulse(duration=freeDu))
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Spin_echo_sche(
    q:str,
    freeduration:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Spin_echo", repetitions=repetitions)
    
    for acq_idx, freeDu in enumerate(freeduration):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu/2))

        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu/2))

        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Double_pi_sche(
    q:str,
    pi_amp_given: any,
    N:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Double pi", repetitions=repetitions)
    amp_={}
    
    for acq_idx, amp in enumerate(pi_amp_given):
        
        amp_[q]=amp
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))

        else:
            sched.add(Reset(q))
        
        for i in range(1,int(N+1)):
            X_pi_p(sched,amp_,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
            X_pi_p(sched,amp_,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched


def XY_Z_timing_sche(
    q:str,
    Z_delay:any,
    three_pulse_gap:float,
    Z_amp:float,
    Z_Du:float,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("XY_Z_timing", repetitions=repetitions)
    
    for acq_idx, Z_d in enumerate(Z_delay):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        sched.add(IdlePulse(duration=three_pulse_gap))

        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=three_pulse_gap))

        sched.add(IdlePulse(duration=40*1e-9)) #prevent readout pulse from colliding the Z pulse 

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,Z_Du,q,spec_pulse,freeDu=three_pulse_gap*2+pi_Du[q]-Z_d-Z_delay_revised[q])

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Zgate_T1_sche(
    q:str,
    freeduration:any,
    Z_amp:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Zgate_T1", repetitions=repetitions)

    for acq_idx, freeDu in enumerate(freeduration):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu))

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,freeDu,q,spec_pulse,freeDu=-Z_delay_revised[q])

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Zgate_T1_without_Zgate_sche(
    q:str,
    freeduration:any,
    Z_amp:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    sched = Schedule("Zgate_T1_without_Zgate", repetitions=repetitions)

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("T1", repetitions=repetitions)
    
    for acq_idx, freeDu in enumerate(freeduration):
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu))

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,freeDu,q,spec_pulse,freeDu=-Z_delay_revised[q])

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched



def Ramsey_sche(
    q:str,
    New_fxy:any,
    freeduration:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Ramsey", repetitions=repetitions)
    
    for acq_idx, freeDu in enumerate(freeduration):
        
        sched.add(
            SetClockFrequency(clock=q+ ".01", clock_freq_new= New_fxy))
        
        sched.add(IdlePulse(duration=400*1e-9))

        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu))

        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched

def Virtual_Z_Ramsey_sche(
    detect_q:str,
    freeduration:any,
    Z_amp:any,
    virtual_detuning:float,
    Exper_config_input:any,
    Compensated_Z_dict:dict,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[detect_q],Exper_config_input.Readout_data.pulse_shape_info[detect_q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[detect_q],Exper_config_input.XY_data.pulse_shape_info[detect_q]
    
    sched = Schedule("Virtual_Z_Ramsey", repetitions=repetitions)
    
    for acq_idx, freeDu in enumerate(freeduration):
        
        phase= freeDu*virtual_detuning*360
        
        sched.add(IdlePulse(duration=400*1e-9))

        if Active_reset:
            sched.add(ConditionalReset(detect_q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1))
        else:
            sched.add(Reset(detect_q))
        
        X_pi_2_p(sched,pi_amp,pi_Du,detect_q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu))

        X_pi_2_p_virtual_Z(sched,pi_amp,pi_Du,phase,detect_q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        spec_pulse = Readout(sched,detect_q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,freeDu,detect_q,spec_pulse,pi_Du[detect_q]-Z_delay_revised[detect_q])

        Z_compensate(sched,detect_q,Z_amp,Compensated_Z_dict,freeDu,spec_pulse,Exper_config_input,pi_Du[detect_q])

        Integration(sched,detect_q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[detect_q]))

    return sched

def Cryoscope_sche(
    q:str,
    Tomography:str,
    freeduration:any,
    Z_pulse_correction:bool,
    Z_amp:float,
    Z_Du:any,
    buffer_time:float,
    Exper_config_input:any,
    Anal_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    sched = Schedule("Cryoscope", repetitions=repetitions)
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    for acq_idx, Z_Du_ in enumerate(Z_Du):

        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        sched.add(Reset(q))
        
        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=buffer_time))

        sched.add(IdlePulse(duration=freeduration))

        sched.add(IdlePulse(duration=buffer_time))

        if Tomography=='X_pi_2':
            X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif Tomography=='Y_pi_2':
            Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        else:
            raise ValueError ('Inputed tomographic pulse is not defined yet!')
        
        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
        
        if Z_Du_>0:
            if Z_pulse_correction:
                cryo_info= Anal_config_input.Zq_gate_data.Cryoscope[q]
                length= int((Z_Du_)*1e9+1)
                t_samples,Z_waveform= np.linspace(0,Z_Du_,length), np.array([Z_amp]*length)
                Z_waveform_New = apply_predistortion(t_samples, 
                                                    Z_waveform, 
                                                    cryo_info,
                                                    plot=False)
                Z_predistort(sched,t_samples,Z_waveform_New,q,spec_pulse,freeDu=pi_Du[q]+buffer_time+freeduration-Z_Du_-Z_delay_revised[q])
            else:
                Z(sched,Z_amp,Z_Du_,q,spec_pulse,freeDu=pi_Du[q]+buffer_time+freeduration-Z_Du_-Z_delay_revised[q])
            
        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)
        
        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Zgate_Ramsey_sche(
    q:str,
    New_fxy:float,
    freeduration:any,
    Z_amp:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Zgate_Ramsey", repetitions=repetitions)
    
    for acq_idx, freeDu_ in enumerate(freeduration):
        
        sched.add(
            SetClockFrequency(clock=q+ ".01", clock_freq_new= New_fxy))
        
        if Active_reset:
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=acq_idx,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
        else:
            sched.add(Reset(q))
        
        
        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

        sched.add(IdlePulse(duration=freeDu_), label=f"buffer {acq_idx}")

        X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)   

        spec_pulse = Readout(sched,q,R_amp,R_duration,freeDu=0,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Z(sched,Z_amp,freeDu_,q,spec_pulse,freeDu=pi_Du[q]-Z_delay_revised[q])

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)

        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched



def Pi_odd_SS_sche(
    q:str,
    Delay_time:float,
    freeDu:float,
    New_fxy:float,
    ringdown:float,
    scrambling_amp:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Charge parity switching", repetitions=repetitions)

    sched.add(
        SetClockFrequency(clock=q+ ".01", clock_freq_new= New_fxy))

    spec_pulse1 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse1,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    sched.add(IdlePulse(duration=ringdown))

    X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

    sched.add(IdlePulse(duration=freeDu))

    Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given) 

    sched.add(IdlePulse(duration=40*1e-9))
    
    spec_pulse2 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse2,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)
    
    sched.add(IdlePulse(duration=ringdown))

    #--------Added delay time + scrambling pulse--------
    times,res= divmod(Delay_time, 10*1e-6)

    for i in range(int(times)):
        sched.add(IdlePulse(duration=10*1e-6-pi_Du[q]))
        X_theta(sched,scrambling_amp,pi_Du[q],q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    
    res= res-40*1e-9
    if res< pi_Du[q]:
        pass
    elif res> pi_Du[q]:
        sched.add(IdlePulse(duration=res-pi_Du[q]))
        X_theta(sched,scrambling_amp,pi_Du[q],q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

    return sched

def Photon_Pi_odd_SS_sche(
    q:str,
    Delay_time:float,
    freeDu:float,
    New_fxy:float,
    ringdown:float,
    Stark_amp:float,
    scrambling_amp:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Charge parity switching", repetitions=repetitions)

    sched.add(
        SetClockFrequency(clock=q+ ".01", clock_freq_new= New_fxy))

    spec_pulse1 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse1,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    sched.add(IdlePulse(duration=ringdown))

    X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

    sched.add(IdlePulse(duration=freeDu))

    Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given) 

    sched.add(IdlePulse(duration=40*1e-9))
    
    spec_pulse2 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse2,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)
    
    sched.add(IdlePulse(duration=ringdown))

    #--------Added delay time + scrambling pulse--------
    times,res= divmod(Delay_time, 10*1e-6)

    for i in range(int(times)):
        sched.add(IdlePulse(duration=10*1e-6-pi_Du[q]))
        X_theta(sched,scrambling_amp,pi_Du[q],q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    
    res= res-40*1e-9
    if res< pi_Du[q]:
        pass
    elif res> pi_Du[q]:
        sched.add(IdlePulse(duration=res-pi_Du[q]))
        X_theta(sched,scrambling_amp,pi_Du[q],q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
    Stark_pulse_2(sched,Stark_amp,Delay_time,q,spec_pulse2,ringdown,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    sched.add(IdlePulse(duration=ringdown))
    
    return sched

def Qubit_SS_sche(
    q:str,
    ini_state:str,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    Reset_cycle:int,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Single shot active reset", repetitions=repetitions)

    if Active_reset:
        for i in range(Reset_cycle):
            sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=i,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
    else:
        sched.add(Reset(q))

    if ini_state=='e': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    else: None

    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)
    
    if Active_reset:
        sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Qubit_inte_SS_sche(
    q:str,
    ini_state:str,
    R_duration_given:any,
    R_integration_given:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Single shot active reset", repetitions=repetitions)

    if Active_reset:
        sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=1,pulse_type_xy=pulse_type_xy,pulse_shape_info_xy=pulse_shape_info_xy,pulse_type_r=pulse_type_r,pulse_shape_info_r=pulse_shape_info_r))
    else:
        sched.add(Reset(q))

    if ini_state=='e': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    else: None

    spec_pulse = Readout(sched,q,R_amp,R_duration_given,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration_given,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    if Active_reset:
        sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))

    return sched


def Three_states_SS_sche(
    q:str,
    ini_state:str,
    pi_01_amp: dict,
    pi_01_Du: dict,
    pi_12_amp: dict,
    pi_12_Du: dict,
    R_amp: dict,
    R_duration: dict,
    R_integration:dict,
    R_inte_delay:dict,
    repetitions:int=1,
) -> Schedule:
    
    pi_12_amp= Exper_config.XY_data.pi_12_amp
    pi_12_Du= Exper_config.XY_data.pi_12_Du
    pi_01_amp= Exper_config_input.XY_data.pi_01_amp
    pi_01_Du= Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay

    sched = Schedule("Single shot", repetitions=repetitions)
    
    sched.add(Reset(q))
    
    sched.add(IdlePulse(duration=5000*1e-9))
    
    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
    
    if ini_state=='e': 
        X_pi_p(sched,pi_01_amp,pi_01_Du,q,spec_pulse,freeDu=0)
    elif ini_state=='f': 
        X_pi_p(sched,pi_01_amp,pi_01_Du,q,spec_pulse,freeDu=pi_12_Du[q])
        X_pi_p_12(sched,pi_12_amp,pi_12_Du,q,spec_pulse,freeDu=0)
    else: None
        
    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    return sched


def Qubit_amp_SS_sche(
    frequency:float,
    q:str,
    ini_state:str,
    R_amp_given: any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Single shot", repetitions=repetitions)
    sched.add_resource(ClockResource(name=q+ ".ro", freq=frequency))
    sched.add(SetClockFrequency(clock= q+ ".ro", clock_freq_new=frequency))

    if Active_reset:
        sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=1,pulse_type_xy=pulse_type_xy,pulse_shape_info_xy=pulse_shape_info_xy,pulse_type_r=pulse_type_r,pulse_shape_info_r=pulse_shape_info_r))
    else:
        sched.add(Reset(q))
    
    if ini_state=='e': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
    else: None

    spec_pulse = Readout(sched,q,R_amp_given,R_duration,powerDep=True,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    if Active_reset:
        sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    return sched

def Qubit_SS_QND_sche(
    q:str,
    exp_type:str,
    ringdown:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:
       
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    
    sched = Schedule("QND", repetitions=repetitions)
    
    sched.add(Reset(q))

    if exp_type=='b': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    else: None

    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    sched.add(IdlePulse(duration=ringdown))

    spec_pulse1= Second_readout_pulse(sched,R_amp,R_duration,q,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse1,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)

    return sched


def Readout_opt_abc_sche(
    q:str,
    exp_type:str,
    ringdown:float,
    R_amp_in:float,
    R_pulse_time_in:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]

    R_duration[q]= R_pulse_time_in
    R_integration[q]= R_pulse_time_in

    sched = Schedule("Readout_pulse_shape_full_optimization", repetitions=repetitions)

    sched.add(Reset(q))

    if exp_type=='b': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    else: None

    spec_pulse = Readout(sched,q,R_amp_in,R_duration,powerDep=True,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    sched.add(IdlePulse(duration=ringdown))

    if exp_type=='c': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
    else: None

    spec_pulse1= Second_readout_pulse(sched,R_amp_in,R_duration,q,powerDep=True,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse1,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)

    return sched



def Trace_sche(
    q:str,
    ini_state:str,
    Exper_config_input:any,
    trace_recordlength:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Trace", repetitions=repetitions)
    
    sched.add(Reset(q))
    
    if ini_state=='e': 
        X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        
    else: None

    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)
    
    Integration(sched,q,{q:0},R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=False,get_trace=True,trace_recordlength=trace_recordlength)

    return sched

def Multi_2Q_SS_sche(
    q:list,
    ini_state:list,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_1,pulse_shape_info_r_1= Exper_config_input.Readout_data.pulse_type[q[0]],Exper_config_input.Readout_data.pulse_shape_info[q[0]]
    pulse_type_xy_1, pulse_shape_info_xy_1= Exper_config_input.XY_data.pulse_type[q[0]],Exper_config_input.XY_data.pulse_shape_info[q[0]]
    pulse_type_r_2,pulse_shape_info_r_2= Exper_config_input.Readout_data.pulse_type[q[1]],Exper_config_input.Readout_data.pulse_shape_info[q[1]]
    pulse_type_xy_2, pulse_shape_info_xy_2= Exper_config_input.XY_data.pulse_type[q[1]],Exper_config_input.XY_data.pulse_shape_info[q[1]]

    sched = Schedule("Multi_single shot", repetitions=repetitions)
    
    if Active_reset:
        sched.add(ConditionalReset(q[0],Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=2,pulse_type_xy=pulse_type_xy_1,pulse_shape_info_xy=pulse_shape_info_xy_1,pulse_type_r=pulse_type_r_1,pulse_shape_info_r=pulse_shape_info_r_1))
        sched.add(ConditionalReset(q[1],Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=3,pulse_type_xy=pulse_type_xy_2,pulse_shape_info_xy=pulse_shape_info_xy_2,pulse_type_r=pulse_type_r_2,pulse_shape_info_r=pulse_shape_info_r_2))
    else:
        sched.add(Reset(q[0]))

    if ini_state[0]=='e' and ini_state[1]=='e':
        first_XY= X_pi_p(sched,pi_amp,pi_Du,q[0],pulse_type=pulse_type_xy_1, pulse_shape_info=pulse_shape_info_xy_1,align_with_other_XY=False,align_target=None)
        X_pi_p(sched,pi_amp,pi_Du,q[1],pulse_type=pulse_type_xy_2, pulse_shape_info=pulse_shape_info_xy_2,align_with_other_XY=True,align_target=first_XY)   
    else:
        for i in range(len(q)):
            if ini_state[i]=='e': 
                if i==0:
                    X_pi_p(sched,pi_amp,pi_Du,q[0],pulse_type=pulse_type_xy_1, pulse_shape_info=pulse_shape_info_xy_1,align_with_other_XY=False,align_target=None)  
                elif i==1:
                    X_pi_p(sched,pi_amp,pi_Du,q[1],pulse_type=pulse_type_xy_2, pulse_shape_info=pulse_shape_info_xy_2,align_with_other_XY=False,align_target=None)   
            else: None
        
    spec_pulse = Readout(sched,q[0],R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_1,pulse_shape_info=pulse_shape_info_r_1)
    Multi_Readout(sched,q[1],spec_pulse,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_2,pulse_shape_info=pulse_shape_info_r_2)    
    Integration(sched,q[0],R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)
    Integration(sched,q[1],R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)

    if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q[0]]))
    return sched


def iSwap_sche(
    q:list,
    target_pi:str,
    sweep_bias_q:str,
    Z_amp:any,
    freeduration:any,
    Exper_config_input:any,
    Compensated_Z_dict:dict,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    single_shot:bool,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    Z_delay_revised= Exper_config_input.Zq_data.Zq_delay
    pulse_type_r_1,pulse_shape_info_r_1= Exper_config_input.Readout_data.pulse_type[q[0]],Exper_config_input.Readout_data.pulse_shape_info[q[0]]
    pulse_type_xy_1, pulse_shape_info_xy_1= Exper_config_input.XY_data.pulse_type[q[0]],Exper_config_input.XY_data.pulse_shape_info[q[0]]
    pulse_type_r_2,pulse_shape_info_r_2= Exper_config_input.Readout_data.pulse_type[q[1]],Exper_config_input.Readout_data.pulse_shape_info[q[1]]
    pulse_type_xy_2, pulse_shape_info_xy_2= Exper_config_input.XY_data.pulse_type[q[1]],Exper_config_input.XY_data.pulse_shape_info[q[1]]
    pulse_type_xy_tar, pulse_shape_info_xy_tar= Exper_config_input.XY_data.pulse_type[target_pi],Exper_config_input.XY_data.pulse_shape_info[target_pi]
  
    sched = Schedule("iSwap", repetitions=repetitions)
    
    for acq_idx, Z_amp in enumerate(Z_amp):
        freeDu= freeduration
        if Active_reset:
            sched.add(ConditionalReset(q[0],Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=2,pulse_type_xy=pulse_type_xy_1,pulse_shape_info_xy=pulse_shape_info_xy_1,pulse_type_r=pulse_type_r_1,pulse_shape_info_r=pulse_shape_info_r_1))
            sched.add(ConditionalReset(q[1],Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=3,pulse_type_xy=pulse_type_xy_2,pulse_shape_info_xy=pulse_shape_info_xy_2,pulse_type_r=pulse_type_r_2,pulse_shape_info_r=pulse_shape_info_r_2))
        else:
            sched.add(Reset(q[0])) 

        X_pi_p(sched,pi_amp,pi_Du,target_pi,pulse_type=pulse_type_xy_tar,pulse_shape_info=pulse_shape_info_xy_tar)
        
        sched.add(IdlePulse(duration=freeDu))

        spec_pulse = Readout(sched,q[0],R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_1,pulse_shape_info=pulse_shape_info_r_1)
        Multi_Readout(sched,q[1],spec_pulse,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_2,pulse_shape_info=pulse_shape_info_r_2) 

        Integration(sched,q[0],R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=0,single_shot=single_shot,get_trace=False,trace_recordlength=0)  
        Integration(sched,q[1],R_inte_delay,R_integration,spec_pulse,acq_index=acq_idx,acq_channel=1,single_shot=single_shot,get_trace=False,trace_recordlength=0)
            
        Z(sched,Z_amp,freeDu,sweep_bias_q,spec_pulse,freeDu=-Z_delay_revised[sweep_bias_q])

        Z_compensate(sched,sweep_bias_q,Z_amp,Compensated_Z_dict,freeDu,spec_pulse,Exper_config_input,0)

        if Active_reset:
            sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q[0]]))
    return sched


def SQ_RB_sche(
    q:str,
    RB_circuit:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("SQ_RB", repetitions=repetitions)

    if Active_reset:
        sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
    else:
        sched.add(Reset(q))
    
    for k in range(len(RB_circuit)):
        if RB_circuit[k]=='X_pi_2':
            X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='X_-pi_2':
            X_pi_2_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_pi_2':
            Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_-pi_2':
            Y_pi_2_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)  
        elif RB_circuit[k]=='X_pi':
            X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='X_-pi':
            X_pi_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_pi':
            Y_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_-pi':
            Y_pi_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        else:
            raise KeyError ('RB sequence transpile fails')
        
    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)

    if Active_reset:
        sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))
    
    return sched



def SQ_PB_sche(
    q:str,
    Tomography:str,
    RB_circuit:any,
    Exper_config_input:any,
    Active_reset:bool,
    Active_reset_buffer_time:float,
    repetitions:int=1,
) -> Schedule:
    
    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("SQ_RB", repetitions=repetitions)

    if Active_reset:
        sched.add(ConditionalReset(q,Exper_config_input,Active_reset_buffer_time,pi_amp,pi_Du,R_amp,R_duration,R_inte_delay,R_integration,acq_index=0,acq_channel=1,pulse_type_xy=pulse_type_xy_given,pulse_shape_info_xy=pulse_shape_info_xy_given,pulse_type_r=pulse_type_r_given,pulse_shape_info_r=pulse_shape_info_r_given))
    else:
        sched.add(Reset(q))

    for k in range(len(RB_circuit)):
        if RB_circuit[k]=='X_pi_2':
            X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='X_-pi_2':
            X_pi_2_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_pi_2':
            Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_-pi_2':
            Y_pi_2_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)  
        elif RB_circuit[k]=='X_pi':
            X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='X_-pi':
            X_pi_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_pi':
            Y_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        elif RB_circuit[k]=='Y_-pi':
            Y_pi_m(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        else:
            raise KeyError ('RB sequence transpile fails')
        
    if Tomography=='I':
        pass
    elif Tomography=='X_pi_2':
        X_pi_2_p(sched,pi_amp,pi_Du,q)
    elif Tomography=='Y_pi_2':
        Y_pi_2_p(sched,pi_amp,pi_Du,q)
    else:
        raise ValueError ('Inputed tomographic pulse is not defined yet!')
    
    spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=0,acq_channel=0,single_shot=False,get_trace=False,trace_recordlength=0)

    if Active_reset:
        sched.add(IdlePulse(duration=Active_reset_buffer_time-R_inte_delay[q]))    
    return sched


    
def RILB_sche(
    q:str,
    Gate_number:int,
    Set_idx:int,
    Circuit_base:list,
    ring_down:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("RILB", repetitions=repetitions)

    Circuit= Circuit_base[Set_idx]

    sched.add(Reset(q)) 

    for i in range(Gate_number):

        spec_pulse = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

        Integration(sched,q,R_inte_delay,R_integration,spec_pulse,acq_index=i,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

        sched.add(IdlePulse(duration=ring_down))   

        if Circuit[i]==0: 
            sched.add(IdlePulse(duration=pi_Du[q]))    
        else:
            X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        #X_pi_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)
        # sched.add(IdlePulse(duration=pi_Du[q]))  

    return sched    
    

def Correlation_pi_odd_SS_sche(
    q:str,
    Correlation_time:float,
    freeDu:float,
    gap:float,
    New_fxy:float,
    ringdown:float,
    Exper_config_input:any,
    repetitions:int=1,
) -> Schedule:

    pi_amp=Exper_config_input.XY_data.pi_01_amp
    pi_Du=Exper_config_input.XY_data.pi_01_Du
    R_amp         = Exper_config_input.Readout_data.R_amp
    R_duration    = Exper_config_input.Readout_data.R_duration
    R_integration = Exper_config_input.Readout_data.R_integration
    R_inte_delay  = Exper_config_input.Readout_data.R_inte_delay 
    pulse_type_r_given,pulse_shape_info_r_given= Exper_config_input.Readout_data.pulse_type[q],Exper_config_input.Readout_data.pulse_shape_info[q]
    pulse_type_xy_given, pulse_shape_info_xy_given= Exper_config_input.XY_data.pulse_type[q],Exper_config_input.XY_data.pulse_shape_info[q]
    
    sched = Schedule("Correlation charge_parity switching", repetitions=repetitions)

    sched.add(
        SetClockFrequency(clock=q+ ".01", clock_freq_new= New_fxy))
    
    #--------First sequence--------

    spec_pulse1 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse1,acq_index=0,acq_channel=0,single_shot=True,get_trace=False,trace_recordlength=0)

    sched.add(IdlePulse(duration=ringdown))

    X_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given)

    sched.add(IdlePulse(duration=freeDu))

    Y_pi_2_p(sched,pi_amp,pi_Du,q,pulse_type=pulse_type_xy_given, pulse_shape_info=pulse_shape_info_xy_given) 

    sched.add(IdlePulse(duration=gap))
    
    spec_pulse2 = Readout(sched,q,R_amp,R_duration,powerDep=False,pulse_type=pulse_type_r_given,pulse_shape_info=pulse_shape_info_r_given)

    Integration(sched,q,R_inte_delay,R_integration,spec_pulse2,acq_index=0,acq_channel=1,single_shot=True,get_trace=False,trace_recordlength=0)
    
    sched.add(IdlePulse(duration=ringdown))

    #--------Correlation sweeping time--------

    sched.add(IdlePulse(duration=Correlation_time))

    return sched
