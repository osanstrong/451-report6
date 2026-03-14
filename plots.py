import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

SKIP_SPEC = 0 #First 10 entries seem to correspond to negative energy?

def get_spec_cps(path, crop=300):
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
                dat_start = i+2+SKIP_SPEC
            elif "ROI" in line:
                dat_end = i
        spec_c = np.array([float(l.replace(" ","")) for l in lines[dat_start:dat_end]])
        return spec_c[:crop] / time_s
                

def vbar(x, label, c=None, style="dashed"):
    [ymin, ymax] = plt.ylim()
    plt.vlines(x, ymin, ymax, label=label, colors=c, linestyles=style)
    plt.ylim(ymin, ymax)

# Stats
def mean(dat_list) -> float:
    return sum(dat_list) / len(dat_list)

def deviations(dat_list) -> list[float]:
    dat_mean = mean(dat_list)
    return [(n-dat_mean) for n in dat_list]

def sample_variance(dat_list) -> float:
    devs = deviations(dat_list)
    n = len(dat_list)
    return sum([dev*dev for dev in devs]) / (n-1)

def sample_stddev(dat_list) -> float:
    return sample_variance(dat_list)**0.5

def scl(dat_list, factor) -> list:
    return [factor*dat for dat in dat_list]

    
isotopes = ["22Na", "54Mn", "60Co", "133Ba", "137Cs"]
bg_spec = get_spec_cps("dat/Calibration/background(15MIN).Spe")
bg_chan = np.array([i for i in range(len(bg_spec))])
iso_specs = {}
for iso in isotopes:
    iso_specs[iso] = get_spec_cps(f"dat/Calibration/{iso}calib.Spe") - bg_spec


iso_cals = { # keV / channel
    # "22Na-g": 511 / iso_specs["22Na"].argmax(),
    "22Na" : 1274.5 / (173-SKIP_SPEC),
    "54Mn" : 834.8 / (115-SKIP_SPEC),
    "60Co" : 1173.2 / (iso_specs["60Co"].argmax()+1),
    "133Ba" : 356 / (50.5-SKIP_SPEC),
    "137Cs" : 661.657 / (iso_specs["137Cs"].argmax()+1)
}

calraws = [iso_cals[key] for key in iso_cals]
calmean = mean(calraws)
calsdev = sample_stddev(calraws)

print(iso_cals)
print(f"Calibration coeff: {calmean}+-{calsdev} keV/bin")
print(bg_spec)
plt.plot(bg_chan, bg_spec, label="Background")
for iso in isotopes:
    iso_spec = get_spec_cps(f"dat/Calibration/{iso}calib.Spe")
    plt.plot(bg_chan, iso_spec, label=f"{iso}")
plt.xlabel("Channel Number")
plt.ylabel("Counts per second")
plt.legend()
plt.show()

# bg_chan = np.array([i for i in range(len(bg_spec))])
# # plt.plot(bg_chan, bg_spec, label="Background")
# for iso in isotopes:
#     iso_spec = iso_specs[iso]
#     plt.plot(bg_chan, iso_spec, label=f"{iso}")

# plt.plot(bg_chan, iso_specs["54Mn"], label="Mn-54")
# plt.plot(bg_chan, iso_specs["137Cs"], label="Cs-137")
# plt.xlabel("Channel Number")
# plt.ylabel("Counts per second")
# plt.legend()
# plt.show()


mec2 = 511 # keV, rest mass in units of energy
J_per_MeV = 1.602e-13
J_per_keV = J_per_MeV * 1e-3
keV_per_J = 1/J_per_keV
PI = np.pi


def get_compton_Ee(Eg, theta):
    # Eg in keV
    Ee = Eg - get_compton_Egp(Eg, theta)
    return Ee
def get_compton_Egp(Eg, theta):
    # Eg in keV
    Egp = Eg / (1 + (Eg/mec2)*(1-np.cos(theta)))
    return Egp

# Full Energy Gamma
# "Backscatter Peak": get_compton_Egp(, PI)
# "Compton Edge": get_compton_Ee(, PI), 
# "Single-escape peak": mec2,
# "Double-escape peak": 2*mec2
plot_markers = {
    "137Cs":{
        "Backscatter Peak": get_compton_Egp(661.657, PI),
        "Compton Edge": get_compton_Ee(661.657, PI),
        "Full-energy gamma peak": 661.657,
        # "Single-escape peak": mec2,
        # "Double-escape peak": 2*mec2,
    },
    "22Na":{
        "Full-energy gamma peak": 1274.5,
        "Backscatter Peak": get_compton_Egp(1274.5, PI),
        "Compton Edge": get_compton_Ee(1274.5, PI), 
        "Single-escape peak": mec2,
        "Double-escape peak": 2*mec2
    },
    "60Co":{
        "Full-energy gamma peak": 1173.2,
        "Backscatter Peak": get_compton_Egp(1173.2, PI),
        "Compton Edge": get_compton_Ee(1173.2, PI), 
        "Single-escape peak": mec2,
        "Double-escape peak": 2*mec2
    },
    "54Mn":{
        "Full-energy gamma peak": 834.8,
        "Backscatter Peak": get_compton_Egp(834.8, PI),
        "Compton Edge": get_compton_Ee(834.8, PI), 
        # "Single-escape peak": mec2,
        # "Double-escape peak": 2*mec2
    },
    "133Ba":{
        "Full-energy gamma peak": 356,
        "Backscatter Peak": get_compton_Egp(356, PI),
        "Compton Edge": get_compton_Ee(356, PI), 
        # "Single-escape peak": mec2,
        # "Double-escape peak": 2*mec2
    },
}

# target = "60Co"
for target in isotopes:
    spec = iso_specs[target]
    pois = plot_markers[target]
    ci = 0
    plt.plot(bg_chan*calmean, spec, label=target, c=f"C{ci}")
    for poi in pois:
        ci+=1
        vbar(pois[poi], label=poi, c=f"C{ci}")
    plt.xlabel("Channel Number")
    plt.ylabel("Counts per second")
    plt.legend()
    plt.show()
