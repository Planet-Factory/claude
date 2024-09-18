from tkinter import *
from matplotlib.figure import Figure 
from matplotlib.backends.backend_tkagg import (FigureCanvasTkAgg,  
NavigationToolbar2Tk) 
from functools import partial
import construct_atmosphere as cs
import simulation as simulation
from claude_constants import DAY
from claude_plotting import plotting_init, pixel_boundaries_viz, visualise_pixels


sun_lon = 0  # where the sun is initially overhead
time = 0     # start the clock

def get_sun_lon():
    return sun_lon

def set_sun_lon(v):
    global sun_lon
    sun_lon = v
    return sun_lon

def get_time():
    return time

def set_time(v):
    global time
    time = v
    return time


sim_running = False

def pause_sim():
    global sim_running
    sim_running = False    

def play_sim():
    global sim_running
    sim_running = True

def gui():
    root = Tk()

    root.title("CLAuDE")
    root.geometry("1000x1000")
    
    

    # Control atmposhere build
    # initialise atmosphere, create points at initial temperatures
    atmosphere = cs.build_atmosphere(150)


    # Set up plots
    fig = plotting_init(atmosphere)
    
    # creating the Tkinter canvas 
    # containing the Matplotlib figure 
    canvas = FigureCanvasTkAgg(fig, master = root)   
    canvas.draw() 

    # placing the canvas on the Tkinter window 
    canvas.get_tk_widget().pack() 

    # creating the Matplotlib toolbar 
    toolbar = NavigationToolbar2Tk(canvas, root) 
    toolbar.update() 

    # placing the toolbar on the Tkinter window 
    canvas.get_tk_widget().pack() 

    # Show time

    # Run simulation in loop
    start_button = Button(master = root, text="Run Sim", command=partial(sim_run_shim, atmosphere, fig))
    start_button.pack()

    # OR if paused run one at a time
    pause_button = Button(master = root, text="Pause Sim", command=pause_sim)
    pause_button.pack()

    root.mainloop()


def sim_run_shim(atmosphere, fig):
    if not sim_running:
        play_sim()
    
    while sim_running:
        # output how far we are into the simulation
        print('TIME: ', str(round(get_time() / DAY, 2)).zfill(2), "days")
        # perform calculations, move onto the next time step
        sun_lon, time = simulation.run(get_sun_lon(), get_time(), atmosphere, fig)
        set_sun_lon(sun_lon)
        set_time(time)
