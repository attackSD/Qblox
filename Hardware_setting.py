
#%%
import warnings
from contextlib import suppress
from pathlib import Path
from typing import List, Union, Literal
import pandas as pd
import matplotlib.pyplot as plt
import ipywidgets as widgets 
import numpy as np
from numpy.random import randint
import quantify_core.data.handling as dh
from IPython.display import display
from qblox_instruments import Cluster, ClusterType, PlugAndPlay
from qcodes import Instrument
from qcodes.parameters import ManualParameter
from quantify_core.measurement.control import MeasurementControl
from quantify_core.visualization.pyqt_plotmon import PlotMonitor_pyqt as PlotMonitor
from quantify_scheduler.device_under_test.quantum_device import QuantumDevice
from quantify_scheduler.device_under_test.transmon_element import BasicTransmonElement
from quantify_scheduler.gettables import ScheduleGettable
from quantify_scheduler.instrument_coordinator import InstrumentCoordinator
from quantify_scheduler.instrument_coordinator.components.qblox import ClusterComponent
from quantify_scheduler.resources import ClockResource,BasebandClockResource
from quantify_scheduler.operations.acquisition_library import SSBIntegrationComplex,Trace,ThresholdedAcquisition
from quantify_scheduler.schedules.schedule import Schedule
from quantify_scheduler.operations.pulse_library import (IdlePulse,SetClockFrequency,SquarePulse,GaussPulse,DRAGPulse,NumericalPulse,RampPulse)
from quantify_scheduler.operations.gate_library import X90, Measure, Reset, Rxy, X, Y
from quantify_scheduler.operations.control_flow_library import ConditionalOperation #! Active reset used
from quantify_scheduler.backends.qblox.constants import TRIGGER_DELAY #! Active reset used

from utils.tutorial_utils import (
    set_drive_attenuation,
    set_readout_attenuation,
    show_args,
    show_drive_args,
    show_readout_args,
)
from typing import Callable

#%%
# Configure_measurement_control_loop
def configure_measurement_control_loop(
    device: QuantumDevice, cluster: Cluster, live_plotting: bool = False
) ->(MeasurementControl,InstrumentCoordinator):
    # Close QCoDeS instruments with conflicting names
    for name in [
        "PlotMonitor",
        "meas_ctrl",
        "ic",
        "ic_generic",
        f"ic_{cluster.name}",
    ] + [f"ic_{module.name}" for module in cluster.modules]:
        try:
            Instrument.find_instrument(name).close()
        except KeyError as kerr:
            pass

    meas_ctrl = MeasurementControl("meas_ctrl")
    ic = InstrumentCoordinator("ic")
    ic.timeout(60*60)

    # Add cluster to instrument coordinator
    ic_cluster = ClusterComponent(cluster)
    ic.add_component(ic_cluster)

    if live_plotting:
        # Associate plot monitor with measurement controller
        plotmon = PlotMonitor("PlotMonitor")
        meas_ctrl.instr_plotmon(plotmon.name)

    # Associate measurement controller and instrument coordinator with the quantum device
    device.instr_measurement_control(meas_ctrl.name)
    device.instr_instrument_coordinator(ic.name)

    return (meas_ctrl, ic)




# connect to clusters
def connect_clusters():
    with PlugAndPlay() as p:            # Scan for available devices and display
        device_list = p.list_devices()  # Get info of all devices

    names = {dev_id: dev_info["description"]["name"] for dev_id, dev_info in device_list.items()}
    ip_addresses = {dev_id: dev_info["identity"]["ip"] for dev_id, dev_info in device_list.items()}

    connect_options = widgets.Dropdown(         # Create widget for names and ip addresses *** Should be change into other interface in the future
        options=[(f"{names[dev_id]} @{ip_addresses[dev_id]}", dev_id) for dev_id in device_list],
        description="Select Device",
    )
    display(connect_options)
    return connect_options, ip_addresses
 
# Create quantum device with given q number
def create_quantum_device(HARDWARE_CONFIG:dict,qubits : list) -> QuantumDevice:
    """
        Create the QuantumDevice with the given qubit number and the hardware config.
    """
    quantum_device = QuantumDevice("academia_sinica_device")
    quantum_device.hardware_config(HARDWARE_CONFIG)
    
    # store references
    quantum_device._device_elements = list()

    for i in qubits:
        qubit = BasicTransmonElement(i)
        qubit.measure.acq_channel(i)
        quantum_device.add_element(qubit)
        quantum_device._device_elements.append(qubit)
    
    return quantum_device



def get_connected_modules(cluster: Cluster, filter_fn: Callable):
    def checked_filter_fn(mod: ClusterType) -> bool:
        if filter_fn is not None:
            return filter_fn(mod)
        return True

    return {
        mod.slot_idx: mod for mod in cluster.modules if mod.present() and checked_filter_fn(mod)
    }

        



#%%
def set_attenuation(quantum_device,type:str, q:str, out_att: int):
    """qubit= q0,q1,q2...."""
    hw_config = quantum_device.hardware_config()
    if type=='ro':
        hw_config['hardware_options']['output_att'][q+':res-'+q+'.ro']=out_att
    elif  type=='xy':  
        hw_config['hardware_options']['output_att'][q+':mw-'+q+'.01']=out_att
        hw_config['hardware_options']['output_att'][q+':mw-'+q+'.12']=out_att
    else:
        raise KeyError("type is not ro or xy!")

def set_name(q:str):
    """qubit= q0,q1,q2...."""
    return dict(name=q,
                xy_port=q+':mw',ro_port=q+':res',z_port=q+':fl',
                ro=q+':res-'+q+'.ro',
                ro_ex=q+':res-'+q+'.extral',
                xy_01=q+':mw-'+q+'.01',
                xy_12=q+':mw-'+q+'.12')



# %%
def set_LO_frequency(quantum_device,q:str,type:str,LO_frequency:float):
    hw_config = quantum_device.hardware_config()
    if type=='ro':   
        hw_config['hardware_options']['modulation_frequencies'][q+':res-'+q+'.ro']['lo_freq']= LO_frequency
        hw_config['hardware_options']['modulation_frequencies'][q+':res-'+q+'.extral']['lo_freq']= LO_frequency
    elif  type=='xy':  
        hw_config['hardware_options']['modulation_frequencies'][q+':mw-'+q+'.01']['lo_freq']= LO_frequency
        hw_config['hardware_options']['modulation_frequencies'][q+':mw-'+q+'.12']['lo_freq']= LO_frequency
    else:
        raise KeyError("type is not ro or xy!")

        
    quantum_device.hardware_config(hw_config)

    return quantum_device.hardware_config()
# %%
