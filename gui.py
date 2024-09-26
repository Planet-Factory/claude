import tkinter as tk
from tkinter import ttk
import copy
import sys
sys.setrecursionlimit(10000)
from matplotlib.figure import Figure 
from matplotlib.backends.backend_tkagg import (FigureCanvasTkAgg, NavigationToolbar2Tk) 
from functools import partial
import construct_atmosphere as cs
import simulation as simulation
from claude_constants import DAY
from claude_plotting import plotting_init, pixel_boundaries_viz, visualise_pixels, zonal_visualisation, advection_diagnostic_plotting, plot_pixel_and_neighbour_heating, plot_voxel
import matplotlib.pyplot as plt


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

atmosphere_built = False


def center_window(window, width, height):
    x = (root.winfo_screenwidth() // 2) - (width // 2)
    y = (root.winfo_screenheight() // 2) - (height // 2)
    window.geometry(f'{width}x{height}+{x}+{y}')

class BuildAtmosphereWindow(tk.Frame):
    def __init__(self, master):
        super().__init__()
        self.master = master
        self.master.title("CLAuDE: Build Atmosphere")
        center_window(self.master, 500, 300)
        
        # Control atmposhere build
        # initialise atmosphere, create points at initial temperatures
        tk.Label(self, text="Select number of points in atmosphere").grid(row=0, column=0)
        self.atmosphere_n = tk.Scale(self, from_=100, to=500, orient=tk.HORIZONTAL)
        self.atmosphere_n.grid(row=2, column=0, padx=10, pady=10)
        self.atmosphere_n.set(150)
        
        atmopshere_button = tk.Button(self, text="Build Atmosphere", command=self.build_atmosphere)
        atmopshere_button.grid(row=3, column=0, padx=10, pady=10)
        
        self.pack()
        
    def build_atmosphere(self):
        atmosphere = cs.build_atmosphere(self.atmosphere_n.get())
        for widget in self.winfo_children():
            widget.destroy()
        self.destroy()
        
        SimulationWindow(self.master, atmosphere)


class SimulationWindow(tk.Frame):
    def __init__(self, master, atmosphere):
        super().__init__()
        self.master = master
        self.master.title("CLAuDE: Run Simulation")
        center_window(self.master, 1000, 1000)
        
        self.sim_running = False
        self.atmosphere = atmosphere
        
        self.setup_control_frame()
        self.draw_figure_on_canvas()
        self.setup_pixel_info_frame()
        
        self.pack()
        
    def setup_control_frame(self):
        controls_frame = tk.Frame(self.master)
        controls_frame.place(width=500, height=200)
        controls_frame.pack(fill=tk.BOTH, expand=1)
        
        self.time_str = tk.StringVar()
        self.time_label = tk.Label(controls_frame, textvariable=self.time_str)
        self.time_label.grid(row=0, column=0)
        self.time_str.set("Time...")
        
        start_button = tk.Button(controls_frame, text="Run Sim", command=self.run_sim)
        start_button.grid(row=3, column=0, padx=10, pady=10)
        
        pause_button = tk.Button(controls_frame, text="Pause Sim", command=self.pause_sim)
        pause_button.grid(row=3, column=1, padx=10, pady=10)
    
        step_forwards_button = tk.Button(controls_frame, text="Step Sim Forwards", command=self.step_sim_forwards)
        step_forwards_button.grid(row=3, column=2, padx=10, pady=10)
        
        step_backwards_button = tk.Button(controls_frame, text="Step Sim Backwards (once only)", command=self.step_sim_backwards)
        step_backwards_button.grid(row=3, column=3, padx=10, pady=10)
        
        self.diagnostic_timing_str = tk.StringVar()
        self.diagnostic_timing_str.set("Calculation timings will appear here....")
        self.timing_label = tk.Label(controls_frame, textvariable=self.diagnostic_timing_str, justify="left")
        self.timing_label.grid(row=4, column=0, padx=10, pady=10, columnspan=3, rowspan=2)
        
    def setup_pixel_info_frame(self):
        pixel_info_frame = tk.Frame(self.master)
        pixel_info_frame.pack(fill=tk.BOTH, expand=1)
        
        tk.Label(pixel_info_frame, text="Select pixel:").grid(row=0, column=0, padx=10, pady=10)
        
        self.pixel_selection = tk.StringVar()
        # self.pixel_selection.set("0")
        pixel_values = [pixel.name for pixel in self.atmosphere.pixels]
        pixel_selector = ttk.Combobox(pixel_info_frame, textvariable=self.pixel_selection, values=pixel_values)
        pixel_selector.grid(row=1, column=0, padx=10, pady=10)
        
        checker = tk.Label(pixel_info_frame, textvariable=self.pixel_selection)
        checker.grid(row=1, column=1, padx=10, pady=10)

        master = self.master
        atmosphere = self.atmosphere
        pixel_selection = self.pixel_selection
        inspect_button = tk.Button(pixel_info_frame, text="Inspect pixel", command=partial(PixelInfoWindow, master, atmosphere, pixel_selection))
        inspect_button.grid(row=1, column=2, padx=10, pady=10)

    def draw_figure_on_canvas(self):
        # Set up plots
        self.fig = plotting_init("main_sim")
        
        # creating the Tkinter canvas 
        # containing the Matplotlib figure 
        self.canvas_frame = tk.Frame(self.master)
        self.canvas_frame.pack(fill=tk.BOTH, expand=1)
        
        # Plot selection
        plot_label = tk.Label(self.canvas_frame, text="Select plot type:")
        plot_label.pack()
        self.boundaries_key = "boundaries"
        self.pixels_key = "pixels"
        self.zonal_key = "zonal"
        self.advection_key = "advection"
        self.plot_types = [self.boundaries_key, self.pixels_key, self.zonal_key, self.advection_key]
        self.plot_selection = tk.StringVar()
        self.plot_selection.set(self.zonal_key)
        plot_selector = ttk.Combobox(self.canvas_frame, textvariable=self.plot_selection, values=list(self.plot_types))
        plot_selector.pack()
        
        sumbit_plot_button = tk.Button(self.canvas_frame, text="Change plot without running sim", command=self.plot)
        sumbit_plot_button.pack()
        
        canvas = FigureCanvasTkAgg(self.fig, master = self.canvas_frame)
        canvas.get_tk_widget().pack()
        canvas.draw()

        # creating the Matplotlib toolbar
        toolbar = NavigationToolbar2Tk(canvas, self.canvas_frame) 
        toolbar.update()

    def plot(self):
        if self.plot_selection.get() == self.boundaries_key:
            pixel = self.atmosphere.pixels[int(self.pixel_selection.get())]
            pixel_boundaries_viz(pixel)
        elif self.plot_selection.get() == self.pixels_key:
            visualise_pixels(self.atmosphere)
        elif self.plot_selection.get() == self.zonal_key:
            zonal_visualisation(self.fig, self.atmosphere, get_time())
        elif self.plot_selection.get() == self.advection_key:
            advection_diagnostic_plotting(self.fig, self.atmosphere, int(self.pixel_selection.get()))
        else:
            print("no plot type selected")
    
    def run_sim(self):
        if not self.sim_running:
            self.sim_running = True
    
        while self.sim_running:
            # output how far we are into the simulation
            time_days = 'TIME: ' + str(round(get_time() / DAY, 2)).zfill(2) + 'days'
            print(time_days)
            self.time_str.set(time_days)
            
            # perform calculations, move onto the next time step
            sun_lon, time, timings = simulation.run(get_sun_lon(), get_time(), self.atmosphere, None)
            self.plot()
            
            set_sun_lon(sun_lon)
            set_time(time)
            self.update_timings(timings)
            
            
    def pause_sim(self):
        self.sim_running = False
        
    def step_sim_forwards(self):
        self.prev_atmosphere_state = copy.deepcopy(self.atmosphere)
        
        time_days = 'TIME: ' + str(round(get_time() / DAY, 2)).zfill(2) + 'days'
        print(time_days)
        self.time_str.set(time_days)
        
        # perform calculations, move onto the next time step
        sun_lon, time, timings = simulation.run(get_sun_lon(), get_time(), self.atmosphere, None)
        self.plot()
        
        set_sun_lon(sun_lon)
        set_time(time)
        self.update_timings(timings)
        
    def step_sim_backwards(self):
        self.atmosphere = copy.deepcopy(self.prev_atmosphere_state)
        
        prev_sun_lon, prev_time = simulation.reverse_time_and_sun_lon(get_sun_lon(), get_time())
        set_sun_lon(prev_sun_lon)
        set_time(prev_time)
        
        time_days = 'TIME: ' + str(round(get_time() / DAY, 2)).zfill(2) + 'days'
        print(time_days)
        self.time_str.set(time_days)
        
        simulation.visualise(get_time(), self.atmosphere, self.fig)
        
        next_sun_lon, next_time = simulation.iterate_time(get_sun_lon(), get_time())
        set_sun_lon(next_sun_lon)
        set_time(next_time)

    def update_timings(self, timings: dict):
        self.diagnostic_timing_str.set(f'Overall Update Time:\t\t\t{timings[simulation.TIMING_ALL_PIXEL_UPDATES]:.3g}s\n\
Overall Pixel Temp Update Time:\t\t{timings[simulation.TIMING_PIXEL_TEMP_UPDATES]:.3g}s\n\
Overall Pixel Geopotential Update Time:\t{timings[simulation.TIMING_PIXEL_GEOPOTENTIAL_UPDATES]:.3g}s\n\
Overall Pixel Density Update Time:\t\t{timings[simulation.TIMING_PIXEL_DENSITY_UPDATES]:.3g}s\n\
Overall Pixel H Advection Update Time:\t{timings[simulation.TIMING_PIXEL_ADVECTION_UPDATES]:.3g}s\n\
Overall Pixel Sigma Dot Update Time:\t\t{timings[simulation.TIMING_PIXEL_SIGMA_DOT_UPDATES]:.3g}s\n\
Overall Pixel V Advection Update Time:\t{timings[simulation.TIMING_PIXEL_VERTICAL_ADVECTION_UPDATES]:.3g}s\n\
Overall Pixel Surface Pressure Update Time:\t{timings[simulation.TIMING_PIXEL_SURFACE_PRESSURE_UPDATES]:.3g}s\n\
Overall Atmosphere Wind Update Time:\t{timings[simulation.TIMING_ATMOSPHERE_UPDATE_WIND]:.3g}s\n\
Overall Plotting Time:\t\t\t{timings[simulation.TIMING_PLOTTING]:.3g}s\n')


class PixelInfoWindow(tk.Frame):
    def __init__(self, master, atmosphere, pixel_var):
        super().__init__()
        self.master = tk.Toplevel(master)
        
        self.atmosphere = atmosphere
        self.pixel_name = pixel_var.get()
        
        self.master.title(f'CLAuDE: Pixel Inspection for pixel {self.pixel_name}')
        center_window(self.master, 1000, 1000)
        
        self.draw_figure_on_canvas()
        # self.plot_pixel_neighbour_heating()
        self.plot_voxel()
        
    def draw_figure_on_canvas(self):
        # Set up plots
        self.fig = plotting_init("pixel_info")
        
        # creating the Tkinter canvas 
        # containing the Matplotlib figure 
        self.canvas_frame = tk.Frame(self.master)
        self.canvas_frame.pack(fill=tk.BOTH, expand=1)
        
        canvas = FigureCanvasTkAgg(self.fig, master = self.canvas_frame)
        canvas.get_tk_widget().pack()
        canvas.draw()

        # creating the Matplotlib toolbar
        toolbar = NavigationToolbar2Tk(canvas, self.canvas_frame) 
        toolbar.update()
        
    def plot_pixel_neighbour_heating(self):
        plot_pixel_and_neighbour_heating(self.fig, self.atmosphere, int(self.pixel_name))
        
    def plot_voxel(self):
        plot_voxel(self.fig, self.atmosphere, int(self.pixel_name))

def gui():
    global root
    root = tk.Tk()
    root.eval('tk::PlaceWindow . center')
    
    menu = tk.Menu(root)
    menu.add_command(label="Exit", command=kill_all)
    root.config(menu=menu)

    BuildAtmosphereWindow(root)
    root.mainloop()

def kill_all():
    for widget in root.winfo_children():
        widget.destroy()
    root.destroy()

def build_atmosphere_shim(n: int):
    global atmosphere_built 
    if not atmosphere_built:
        atmosphere_built = True
        
        cs.build_atmosphere(n)


