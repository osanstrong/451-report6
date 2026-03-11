import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


def get_spec_cps(path):
    with open(path, 'r') as file:
        lines = file.read().splitlines()
        time_s = np.nan
        dat_start = 0
        dat_end = 0
        for i in range(len(lines)):
            line = lines[i]
            if "MEAS_TIM" in line:
                time_raw = lines[i+1].split(" ")
                time_s = float(time_raw[0]) + float(time_raw[1])/(10**len(time_raw[1]))
                # print(f"Time: {time_s}s")
            elif "DATA" in line:
                dat_start = i+2
            elif "ROI" in line:
                dat_end = i
        spec_c = np.array([float(l.replace(" ","")) for l in lines[dat_start:dat_end]])
        return spec_c / time_s
                

bg_spec = get_spec_cps("dat/Calibration/background(15MIN).Spe")
# print(bg_spec)
bg_chan = np.array([i for i in range(len(bg_spec))])
plt.plot(bg_chan, bg_spec, label="Background")
plt.xlabel("Channel Number")
plt.ylabel("Counts per second")
plt.legend()
plt.show()