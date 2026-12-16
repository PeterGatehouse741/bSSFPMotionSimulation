# bSSFP simulation with through-plane motion

MATLAB code that simulates how a moving heart muscle changes the bSSFP signal
across the slice. 

This replicates Figure 2 of the revised submitted technical note
to Magnetic Resonance in Medicine, Dresselaers et al.

## You need

* MATLAB, no extra toolboxes (tested with R2025b)

## How to run

1. Download all files into one folder.
2. Run BLOCH\_SIMS\_MAIN\_GitHub\_vs20261202.m.

## Input files

pseq\_1.mat (3D 20 mm), pseq\_2.mat (3D 10 mm), pseq\_3.mat (2D 8 mm): one pulse sequence each. Each file has
a variable 'pseq' with one row per 10 us and 8 columns. Columns 1 to 3 are not
used. Column 4 is the slice gradient (mT/m), column 5 the receiver phase (deg),
column 6 the RF amplitude (uT) and column 7 the RF phase (deg). Column 8 is 1 at
each echo time and 0 otherwise.

Commercial confidentiality required us to replace the Philips RF shapes in column 6 with mathematical models.
For 3D_20mm and 3D_10mm a cosine-apodised sinc function is in the pseq_1.mat and pseq_2.mat files.
For 2D_8mm a cosine-apodised Gaussian function is in the pseq_3.mat file.
The simulations made by this Github code are therefore not an exact match of the simulations in Figure 2 using Philips RF pulse shapes which cannot be published. The expected output graphs of this code are in the subfolder graphs on Github.

The sequence starts with a preparation of TR/2, followed by whole heartbeats.

velocity.mat:

* vz: three through-plane velocity curves (mm/s) of the mid short axis (full
myocardium), one per pulse sequence, one value per 1 ms over one heartbeat.
The measured curve was linearly interpolated to 1 ms steps, its mean was
subtracted (no net displacement) and it was smoothed with a 9 ms moving
average applied forwards and backwards. The curves differ slightly because
the heartbeat is rounded to a whole number of TRs of each sequence.
* RRintv: heartbeat duration (ms)

## Output

Six surface figures of the last heartbeat (Mz and signal for 3D 20 mm, 3D 10 mm
and 2D 8 mm), saved as .fig files in the same folder. These match Figure 2. 

## Disclaimer

This software has been developed for research purposes only, and hence should not be used as a diagnostic tool. In no event shall the authors or distributors be liable to any direct, indirect, special, incidental, or consequential damages arising of the use of this software, its documentation, or any derivatives thereof, even if the authors have been advised of the possibility of such damage.



