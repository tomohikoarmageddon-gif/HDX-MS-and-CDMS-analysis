import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy import integrate as intg
import os
import matplotlib.ticker as mticker

datapath = 'data/cdms_spectrum.csv'  # Set your input spectrum CSV here.
dataset = pd.read_csv(datapath)
x_observed = dataset['Neutral Mass']
y_observed = dataset['Intensity']
x_observed = np.array(x_observed)
y_observed = np.array(y_observed)

# Filter data for x_observed greater than 3,200,000
mask = (y_observed > 0.0) &  (x_observed > 3000000) 
x_observed_filtered = x_observed[mask]
y_observed_filtered = y_observed[mask]

#Data_fit
def multi_gauss(x, *params):
    num_peaks = len(params) // 3
    result = np.zeros_like (x)
    
    for i in range (num_peaks):
        a = params [i * 3]
        m = params [i * 3 + 1]
        sigma = params [i * 3 + 2]
        result += a*np.exp(-(x-m)**2/(2*sigma**2))
    return result

#fragment/empty/full [Intensity, peak位置, peak幅]
param_ini = [0.05, 3700000, 50000, 1, 4600000, 200000]

popt, pcov = curve_fit(multi_gauss, x_observed_filtered, y_observed_filtered, p0=param_ini)

print('Fitted parameters:' + str(popt))
print('Empty Mass:' + str(popt[1]) + 'Da')
print('Full Mass:' + str(popt[4])+ 'Da')

# Calculate total area using numerical integration
total_area = intg.quad(multi_gauss, min(x_observed), max(x_observed), args=tuple(popt))
print('Total area:', total_area)

# Calculate each peak area using numerical integration
def gauss(x, a, m, sigma):
    return a*np.exp(-(x-m)**2/(2*sigma**2))

num_peaks = len(popt) // 3
peak_areas = []

for i in range(num_peaks):
    a = popt[i * 3]
    m = popt[i * 3 + 1]
    sigma = popt[i * 3 + 2]
    peak_area = intg.quad(gauss, min(x_observed), max(x_observed), args = (a, m, sigma))
    peak_areas.append(peak_area)
    print(f'Peak {i+1} area:', peak_area)

# Calculate empty and full ratio
emptyratio = peak_areas[0][0]*100 / (peak_areas[0][0] +  peak_areas[1][0])
fullratio = peak_areas[1][0]*100 / (peak_areas[0][0] +  peak_areas[1][0])
print('Empty: ' + str(emptyratio) + '%')
print('Full: ' + str(fullratio) + '%')

# Set x-axis limit
x_min = min(x_observed)
x_max = max(x_observed)
plt.xlim(x_min, x_max)


# Data plot
plt.plot(x_observed, y_observed, label='Data', color='black')


# Add horizontal line at y=0 from x_observed max to x_fit max
plt.hlines(0, max(x_observed), x_max, color='black')

# Generate fitted data points
x_fit = np.linspace(x_min, x_max, 1000)
y_fit = multi_gauss(x_fit, *popt)

#plt.plot(x_fit, y_fit, label='Fitted Function', color= 'black')

# Set x-axis ticks every 0.5 units
plt.xticks(np.arange(x_min, x_max + 1, 500000), fontsize = 14)

# Add color to each area
colors = ['lightblue', 'pink']  # Add more colors as needed
for i in range(num_peaks):
    a = popt[i * 3]
    m = popt[i * 3 + 1]
    sigma = popt[i * 3 + 2]
    x_fill = np.linspace(m - 3 * sigma, m + 3 * sigma, 100)
    y_fill = gauss(x_fill, a, m, sigma)
    plt.fill_between(x_fill, y_fill, color=colors[i], alpha=0.3)

# Generate fitted data points seperately
colors = ['lightblue','pink'] # Add more colors as needed
for i in range(num_peaks):
    a = popt[i * 3]
    m = popt[i * 3 + 1]
    sigma = popt[i * 3 + 2]
    y_fit_sep = gauss(x_fit, a, m, sigma)
    plt.plot(x_fit, y_fit_sep, color=colors[i], alpha=0.8)

# Add text annotations for empty mass and full mass
empty_mass_text = f'Empty Mass: {popt[1]:.2f} Da'
full_mass_text = f'Full Mass: {popt[4]:.2f} Da'
full_ratio_text = f'Full Ratio: {fullratio:.2f} %'

#Adjust the y position of the text annotations to fit in the plot
plt.text(0.05, 0.95, empty_mass_text, transform=plt.gca().transAxes, fontsize=11, color='black')
plt.text(0.05, 0.90, full_mass_text, transform=plt.gca().transAxes, fontsize=11, color='black')
plt.text(0.05, 0.85, full_ratio_text, transform=plt.gca().transAxes, fontsize=11, color='black')

# Set x-axis and y-axis labels
plt.xlabel('Mass (MDa)',fontsize = 14)
plt.ylabel('Intensity', fontsize = 14)

# Format tick labels with one decimal place and "MDa" unit
def format_mda(x, pos):
    return f'{x/1e6:.1f}'

plt.gca().xaxis.set_major_formatter(mticker.FuncFormatter(format_mda))

#plt.subplots_adjust(top=0.8)

# Save figure with the same name as the CSV file
csv_file_path = datapath
csv_file_name = os.path.splitext(os.path.basename(csv_file_path))[0] # Get the filename without extension
csv_file_directry = os.path.dirname(csv_file_path)
plt.savefig(os.path.join(csv_file_directry, f"{csv_file_name}_plot.png"))

plt.show()