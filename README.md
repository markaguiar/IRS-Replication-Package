
This repository contains the code for "How Good is International Risk Sharing? Stepping outside the Shadow of the Welfare Theorems" by Mark Aguiar, Oleg Itskhoki, and Dmitry Mukhin

It was run on Matlab_R2026a with the Optimization Toolbox (`fmincon`, `fsolve`) and the Statistics and Machine Learning Toolbox (`corr`, `prctile`).


1. Data_Setup.m (called by Analysis.m and Extension_Trade.m) creates the dataset from the WDI data contained in wb_data_1962_2022.csv.  

2. Analysis.m, which calls best_CH.m and counterfactual_local.m, maps the data into allocations and wedges.  The output is Variables.mat.  This file also computes data for Table 2.

3.  "figures_and_tables.m" loads Variables.mat and generates all figures and tables in Section 5 of the paper.  The figures are saved to the "Figures" folder. The tables are printed to the screen.

4.  The Appendix subfolder contains comparable code for the extension with time varying trade costs and preferences.  First run Extension_Trade.m (the counterpart of Analysis.m) and then Figures_and_Tables_Trade.m (the counterpart of figures_and_tables.m).  The figures in Appendix E.1 are generated and stored in the AppendixFigures subfolder.  Appendix tables are printed to screen.

