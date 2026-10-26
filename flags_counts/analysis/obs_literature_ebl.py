from astropy.table import Table
from flags_counts import config

# Construct a table to store IGL/EBL measurements from the literature.
colnames = ['wavelength', 'EBL', 'EBL_L', 'EBL_U', 'type', 'reference', 'unique_id']
data = Table(names=colnames, dtype=['f8', 'f8', 'f8', 'f8', 'U10', 'U50', 'i8'])

# Store the wavelength, measurement with uncertainties, type of 
# measurement, reference, and a unique ID for each source.
data.add_row([1.04, 10.95, 10.95-10.03, 11.86-10.95, 'EXT', 'Carter et al. (2026)', 1])
data.add_row([1.12, 10.63, 10.63-9.62, 11.62-10.63, 'EXT', 'Carter et al. (2026)', 1])
data.add_row([1.24, 10.16, 10.16-9.37, 10.94-10.16, 'EXT', 'Carter et al. (2026)', 1])
data.add_row([1.37, 9.09, 9.09-8.26, 9.96-9.09, 'EXT', 'Carter et al. (2026)', 1])
data.add_row([1.37, 11.31, 11.31-10.45, 12.17-11.31, 'EXT', 'Carter et al. (2026)', 1])

data.add_row([0.903, 11.47, 0.0285*11.47, 0.0285*11.47, 'EXT', 'Tompkins et al. (2026)', 2])
data.add_row([1.054, 11.65, 0.0294*11.65, 0.0294*11.65, 'EXT', 'Tompkins et al. (2026)', 2])
data.add_row([1.153, 11.66, 0.0428*11.66, 0.0428*11.66, 'EXT', 'Tompkins et al. (2026)', 2])
data.add_row([1.247, 11.36, 0.0193*11.36, 0.0193*11.36, 'EXT', 'Tompkins et al. (2026)', 2])
data.add_row([1.392, 10.17, 0.0720*10.17, 0.0720*10.17, 'EXT', 'Tompkins et al. (2026)', 2])
data.add_row([1.540, 10.49, 0.0145*10.49, 0.0145*10.49, 'EXT', 'Tompkins et al. (2026)', 2])

data.add_row([1.3, 10.9, 0.7, 0.7, 'VHE', 'Baxter et al. (2026)', 1])
data.add_row([1.3, 10.0, 0.6, 0.6, 'VHE', 'Baxter et al. (2026)', 1])

data.add_row([1.35, 10.9, 1.3, 1.3, 'VHE', 'Gréaux et al. (2024)', 2])
data.add_row([3.04, 7.9, 0.9, 0.9, 'VHE', 'Gréaux et al. (2024)', 2])

data.add_row([0.883, 10.45, 0.04*10.45, 0.04*10.45, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([1.020, 11.33, 0.06*11.33, 0.06*11.33, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([1.250, 11.21, 0.04*11.21, 0.04*11.21, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([1.650, 10.98, 0.04*10.98, 0.04*10.98, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([2.150, 9.735, 0.10*9.735, 0.10*9.735, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([3.540, 4.583, 0.09*4.583, 0.09*4.583, 'EXT', 'Windhorst et al. (2023)', 3])
data.add_row([4.490, 3.053, 0.05*3.053, 0.05*3.053, 'EXT', 'Windhorst et al. (2023)', 3])

data.add_row([0.88, 10.71, 0.557, 0.557, 'EXT', 'Koushan et al. (2021)', 4])
data.add_row([1.02, 11.58, 0.523, 0.523, 'EXT', 'Koushan et al. (2021)', 4])
data.add_row([1.25, 11.22, 0.552, 0.552, 'EXT', 'Koushan et al. (2021)', 4])
data.add_row([1.65, 11.17, 0.528, 0.528, 'EXT', 'Koushan et al. (2021)', 4])
data.add_row([2.15, 9.42, 0.491, 0.491, 'EXT', 'Koushan et al. (2021)', 4])

data.add_row([0.89, 10.16, 10.16-8.54, 11.71-10.16, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([1.02, 10.48, 10.48-8.68, 12.28-10.48, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([1.25, 10.32, 10.32-8.68, 12.08-10.32, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([1.64, 10.00, 10.00-8.54, 11.71-10.00, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([2.14, 8.68, 8.68-7.41, 10.16-8.68, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([3.52, 5.16, 5.16-4.33, 6.04-5.16, 'EXT', 'Driver et al. (2016)', 5])
data.add_row([4.47, 3.59, 3.59-3.06, 4.13-3.59, 'EXT', 'Driver et al. (2016)', 5])

data.add_row([0.80, 12.4, 1.9, 1.9, 'VHE', 'Biteau \& Williams (2015)', 3])
data.add_row([1.7, 10.8, 0.8, 0.8, 'VHE', 'Biteau \& Williams (2015)', 3])
data.add_row([3.6, 6.7, 0.7, 0.7, 'VHE', 'Biteau \& Williams (2015)', 3])

data.add_row([1.25, 11.7, 2.6, 5.6, 'IGL', 'Keenan et al. (2010)', 6])
data.add_row([1.6, 11.5, 1.5, 4.5, 'IGL', 'Keenan et al. (2010)', 6])
data.add_row([2.12, 10.0, 0.8, 2.8, 'IGL', 'Keenan et al. (2010)', 6])

data.add_row([3.6, 9.0, 0.9, 1.7, 'EXT', 'Levenson \& Wright (2008)', 7])

data.add_row([0.81, 9.3, 1.6, 1.6, 'EXT', 'Totani et al. (2001)', 8])
data.add_row([1.25, 11.5, 1.3, 1.3, 'EXT', 'Totani et al. (2001)', 8])
data.add_row([2.2, 9.0, 1.2, 1.2, 'EXT', 'Totani et al. (2001)', 8])

data.add_row([1.10, 9.7, 1.9, 3, 'IGL', 'Madau \& Pozzetti (2000)', 9])
data.add_row([2.2, 7.9, 1.2, 2.0, 'IGL', 'Madau \& Pozzetti (2000)', 9])

# Save to fits file.
data.write(f'{config.data_dir}/ebl_measurements_v2610.fits', overwrite=True, format='ascii.ecsv')