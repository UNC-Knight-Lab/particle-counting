README: Polymer Analysis MATLAB Scripts
Overview
This repository contains three MATLAB scripts designed for analyzing polymer particle images, processing atomic force microscopy (AFM) data, and generating histograms of particle size distributions. The scripts work together to provide a comprehensive workflow for polymer characterization.

Script 1: Script_Polymer_Analysis.m
Purpose
Analyzes polymer particle images by detecting objects in a mask, fitting ellipses to each particle, and calculating major/minor axis lengths.

Key Features
Image Loading: Reads mask images, count masks, and raw images

Object Detection: Uses bwlabel to identify and count individual particles

Ellipse Fitting: Applies regionprops to fit ellipses to each detected object

Measurement Extraction: Calculates major and minor axis lengths in pixels and nanometers

Visualization: Overlays fitted ellipses on both mask and original images

Histogram Generation: Creates size distribution plots

Input Parameters
maskdir: Path to black and white mask image (TIFF format)

cntmaskdir: Path to count mask image (TIFF format)

rawim: Path to raw image (JPG format)

pixelsize: Pixel-to-nanometer conversion ratio (determined from image scale)

Outputs
majaxnm: Sorted array of major axis lengths in nanometers

measurement_file_of_your_image: Variable containing particle diameter measurements (rename as needed)

Visualization: Ellipse overlays on mask and raw images

Histogram: Size distribution plot with customizable title

Usage Notes
Line 99: Rename the sort(majaxnm) variable to label your measurement file

The script handles multiple images in a sequence (time series analysis)

Script 2: Plotting_YM_Data.m
Purpose
Processes and visualizes Young's Modulus (YM) data from AFM measurements, filtering out artifacts and overlaying results on AFM images.

Key Features
Data Loading: Reads AFM data from text files

Coordinate Extraction: Extracts X, Y positions and YM values

Data Filtering: Removes measurements >100 MPa (mica/cantilever artifacts)

Image Overlay: Plots filtered YM data on AFM reference image

Histogram Preparation: Includes commented code for generating YM histograms

Input Parameters
Data File: qi-data-YYYY.MM.DD-HH.MM.SS.ms_processed-YYYY.MM.DD-HH.MM.SS.txt

Reference Image: qi-fit-YYYY.MM.DD-HH.MM.SS.ms_reference-force-height-default.png

Outputs
Youngs_Modulus_Filtered_MPA: Array of filtered YM values (MPa)

Visualization: 3D scatter plot overlay of filtered YM on AFM image

Figure title: "Filtered YM Data"

Data Processing Steps
Reads data matrix and removes first column

Replaces NaN values with zeros

Extracts X, Y positions and YM values

Converts YM from Pa to MPa (divides by 10^6)

Filters out values ≥100 MPa

Displays filtered data over AFM topography image

Usage Notes
Uncomment histogram section to generate YM distribution plots

Modify file paths and dates to match your data files

Adjust threshold (100 MPa) as needed for your material system

Script 3: Histogram.m
Purpose
Generates publication-ready histograms from particle measurement data, with options for normalization and data export.

Key Features
Histogram Generation: Creates 2-nm bin histograms from 0-50 nm

Data Export: Saves normalized frequency data as space-delimited text files

Statistical Analysis: Calculates mean and standard deviation of particle sizes

Customizable Outputs: Bin centers, frequencies, and normalized distributions

Input Parameters
Combined_measurement_file: Combined measurement array from Script_Polymer_Analysis

bin_centers: Pre-defined bin centers (odd numbers from 1-49)

edges: Bin edges from 0-50 nm (step size = 2)

Outputs
bin_centers_column: Transposed bin centers array

hist_column: Transposed histogram counts

Table: Table with bin centers and normalized frequencies

Text File: nBA5_XTEN2_sonication_nospaghet_2nmbins.txt

Figure: Histogram plot with title, axes labels, and formatting

Particle_mean: Mean particle diameter

Particle_std: Standard deviation of particle diameters

Usage Notes
Line 5: Set X to your combined measurement file variable name

Line 18: Modify output filename as needed

Line 24: Update histogram title

The normalization scales frequencies to a maximum of 1.0

Workflow Integration
Typical Analysis Pipeline
Image Analysis: Run Script_Polymer_Analysis.m on polymer particle images

Data Combination: Combine measurement outputs from multiple images

Histogram Generation: Run Histogram.m on combined measurement file

AFM Data Processing: Run Plotting_YM_Data.m on AFM measurement files (optional)

Dependencies
MATLAB Image Processing Toolbox

MATLAB Statistics and Machine Learning Toolbox

File Naming Conventions
Measurement files: [Sample]_[Condition]_[Binsize]nmbins.txt

Histogram outputs: Auto-named based on sample and conditions

AFM data: Maintain original instrument naming format

Notes for Users
Ensure all image files are in the correct directory or update file paths

Verify pixelsize value matches your image scale

For AFM data, confirm file naming matches your instrument's convention

All scripts include commented sections for customization

Remove or uncomment lines as needed for your specific analysis


