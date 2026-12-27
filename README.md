# Mitochondria Hydraulic Model

A computer model of how muscle mitochondria supply energy during exercise. The model represents fuels and energy
stores as tanks of water, and the reactions between them as pipes.

Wayne Willis and Benjamin Willis wrote the model in Matlab. This repository holds the Matlab code, its stored results, and a Python version
that gives nearly the same results with free software. You do not need Matlab to use the Python version.

1. Getting Started: install Python and SciPy.
2. HowTo: run simulations.
3. Reproduce the manuscript.
4. Known issues.
5. Troubleshoot.
6. License and citation.

If you use this model in your research, please [cite our paper](#6-license-and-citation).
TODO: fill in the link when the paper is published.

## 1. Getting Started

You only need to do this once. First download the model, then choose **one** way to install Python:

- **VS Code.** A comfortable editor that shows files, code and results in one window. Choose this if unsure.
- **Anaconda.** One large download that includes Python, SciPy and an editor named Spyder.
- **Command line.** The smallest install, for people who already use a terminal.

With every option you will type some commands into a "terminal". If you have never used one, read the start of
this guide, up to and including "Navigation on the command line":
https://developer.mozilla.org/en-US/docs/Learn_web_development/Getting_started/Environment_setup/Command_line
You do not need to install any of the extra tools it mentions.

### Download the model

Go to https://github.com/benroywillis/HydraulicMitoModel, click the green "Code" button, then "Download ZIP".
Unzip it somewhere easy to find, such as your Documents folder.
Help: https://docs.github.com/en/repositories/working-with-files/using-files/downloading-source-code-archives

### VS Code

1. Install Python from https://www.python.org/downloads/
   (On Ubuntu or Debian, run `sudo apt install python3-venv` instead.)
2. Install VS Code from https://code.visualstudio.com/download
3. Open VS Code and install the Python extension:
   https://marketplace.visualstudio.com/items?itemName=ms-python.python
4. Choose File > Open Folder, and select the folder that contains this README.
5. Press Ctrl+Shift+P (Cmd+Shift+P on Mac), type "Python: Create Environment", and press Enter.
   Choose "Venv", then your Python version. Tick `requirements.txt` if VS Code offers it.
6. Choose Terminal > New Terminal. A panel opens where you type the commands in the HowTo.
7. Type this to make sure you have every package:

       python -m pip install -r requirements.txt

Help: https://code.visualstudio.com/docs/python/python-tutorial

### Anaconda

1. Install Anaconda Distribution from https://www.anaconda.com/download
   Larger organizations may need a paid license; see https://www.anaconda.com/legal
2. Open "Anaconda Prompt" on Windows, or "Terminal" on Mac and Linux.
3. Type `cd`, a space, and the location of the folder that contains this README, then press Enter. Keep the quotation
   marks. For example (on Windows, use `\` instead of `/`):

       cd "Documents/HydraulicMitoModel-main"

4. Type this to make sure you have every package:

       python -m pip install -r requirements.txt

Type the HowTo commands in this same window. Use Spyder to read and edit the code.
Help: https://www.anaconda.com/docs/getting-started/anaconda/install and https://docs.spyder-ide.org/current/index.html

### Command line

1. Install Python from https://www.python.org/downloads/. For help with your system, see:

   - Windows: https://docs.python.org/3/using/windows.html
   - Mac: https://docs.python.org/3/using/mac.html
   - Linux: https://docs.python.org/3/using/unix.html (Most Linux systems already include Python.)
     On Ubuntu or Debian, also run: `sudo apt install python3-venv`

2. Open "Command Prompt" on Windows, or "Terminal" on Mac and Linux. Type `cd`, a space, and the location of the
   folder that contains this README, then press Enter. Keep the quotation marks. For example (on Windows, use `\`
   instead of `/`):

       cd "Documents/HydraulicMitoModel-main"

3. Install SciPy and the other packages. These commands make a private folder named `.venv` for the packages, so
   nothing else on your computer changes. Type them one at a time, pressing Enter after each.

   Windows (Command Prompt):

       py -m venv .venv
       .venv\Scripts\activate
       python -m pip install -r requirements.txt

   Mac and Linux:

       python3 -m venv .venv
       source .venv/bin/activate
       python -m pip install -r requirements.txt

Help: https://scipy.org/install/ and https://packaging.python.org/en/latest/tutorials/installing-packages/

### What you installed

SciPy solves the equations, NumPy does the arithmetic, openpyxl reads Excel files, and Matplotlib draws graphs.


## 2. HowTo

### Set up script executions

The sections below show each run as a command, such as `python SCRIPT.py OPTIONS`. The first name is the script to
run. Everything after it is the script's options: the simulation name, and extras that start with `--`.

If you use a command line, type the commands as shown. First `cd` to the folder that contains this README, activate
the environment as you did during installation, and type `cd Python`.

If you use VS Code, choose what to run from a menu. If you use Spyder, enter the options in its run settings.
HydraulicModel.py stops with an error if you run it without a simulation name.

**VS Code**

This repository includes a settings file, `.vscode/launch.json`, that sets up the runs for you.

1. Choose File > Open Folder and open the folder that contains this README. VS Code only finds the settings file if
   you open this exact folder, not a folder above or inside it.
2. Select the Run and Debug view in the sidebar.
3. Pick a run from the drop-down list at the top:
   - "Run a simulation and show graphs" (the `--plot` command below)
   - "Run a simulation and save results.csv" (the `--csv` command below)
   - "Compare one simulation with Matlab"
   - "Compare all simulations with Matlab"
   - "Fit time constants"
   - "Reproduce the manuscript"
4. Choose Run > Run Without Debugging. If VS Code shows a list of simulations, pick one.

The numbers appear in the terminal panel. VS Code saves results.csv in the folder that contains this README, and
replaces it each time, so rename any results you want to keep. The triangle button at the top right of the editor
does not use these settings.

To use other options, open `.vscode/launch.json` and change an `args` line. Put each option in its own quotation
marks, separated by commas. If you add a simulation to Protocols.py, add its name to the list in this file too.
Help: https://code.visualstudio.com/docs/python/debugging

**Anaconda (Spyder)**

1. Open Spyder, then open the script from the `Python` folder.
2. Choose Run > Configuration per file.
3. Under the custom configuration for the IPython Console, turn on the command line options and type the script's
   options there, separated by spaces, exactly as they appear in the command. Leave out `python` and the script name.
4. Click Run. Spyder remembers the options for that file, so change them here to run something else.

Graphs appear in Spyder's Plots pane instead of a separate window. For CompareToMatlab.py, choose the external
terminal as the runner in step 3, because it runs several simulations at the same time.
Help: https://docs.spyder-ide.org/current/panes/editor.html

### Run a simulation

    python HydraulicModel.py ProExFlux3min

After a few seconds this prints one row for the end of each exercise stage. The last row should read (this
example leaves out some columns):

        t       NADH    PMF     ATP     PCR     Jbox    Jpdh    Jva
        900.00  7.38    6.62    5.30    5.30    310.16  891.73  1199.99

- `t` is time in seconds.
- `FAT`, `CHO`, `NADH`, `PMF`, `ATP` and `PCR` are water levels in the tanks, in meters.
- Names starting with `J` are flows through the pipes, in mL of water per second: `Jbox` (beta oxidation), `Jpdh`
  (pyruvate dehydrogenase), `Jetc` (electron transport chain), `Jva` (Complex V + ANT), `Jhl` (proton leak),
  `Jso` (electron leak), `Jck` (creatine kinase) and `Jatp` (ATP use).

To see graphs (close the graph window to finish):

    python HydraulicModel.py ProExFlux3min --plot

To save every time step to a file that opens in Excel:

    python HydraulicModel.py ProExFlux3min --csv results.csv

### Choose a simulation

Replace `ProExFlux3min` with any name below. In the "flux" model ATP use is a fixed fraction of its maximum (Vmax).
In the "power" model the simulation fixes the muscle's power output (as a fraction of 28 W) and calculates ATP use
from it.

| Name               | Model | What it simulates                                                   |
|--------------------|-------|---------------------------------------------------------------------|
| ProExFlux3min      | flux  | Rest, then 25, 50, 75, 100% effort, 3 min each                      |
| ProExFlux3minNoCHO | flux  | The same, with no carbohydrate available                            |
| ProExFlux6min      | flux  | Rest, then 25, 65, 85, 100% effort, 6 min each                      |
| S8bFlux            | flux  | Rest, then 25, 50, 75, 100% effort, 6 min each, no carbohydrate, faster fat use at each stage |
| 10stageFlux        | flux  | 25, 65, 85, 100% effort, 6 min each, with a 6 min recovery after each |
| KineticsFlux       | flux  | 25, 50, 75, 100% effort, 6 min each, with a 6 min recovery after each |
| Vmax90secFlux      | flux  | 3 min rest, then 90 sec at 100% effort                              |
| BoltFlux           | flux  | 9.6 sec sprint at 3 times the aerobic maximum                       |
| ProExPower         | power | Rest, then 25, 50, 75, 100% power, 6 min each                       |
| KineticsPower      | power | 32, 59, 81, 100% power, 6 min each, with a 6 min recovery after each |
| Vmax90secPower     | power | 3 min rest, then 90 sec at 100% power                               |

### Compare Python with Matlab

    python CompareToMatlab.py

This runs the ten simulations that have stored Matlab results (all but S8bFlux) and compares them with the stored Matlab results. It can take a minute or more. To
check just one, add its name. To list every value that differs by more than 0.1%, add `--verbose`. To accept a
different percentage, add `--tol` and a number: `--tol 0.5` accepts 0.5%.

`ok` means every value agrees with Matlab within 0.1%. A number instead of `ok` counts the values that do not. Expect
some numbers on the "fluxes" lines, on the "course" lines of the three ProExFlux simulations, and on every
Vmax90secPower line. Known issues explains all three.

### Fit time constants

    python FitKinetics.py

This fits a time constant (tau) to each response in Figures 14 and 17, Table 12 and Supplemental Data S9, and prints it
next to the manuscript's value. A second table compares the start of exercise (ON) with recovery (OFF) for Supplemental
Data S9c. It takes about 15 seconds. See Known issues for the values that differ.

### What each file does

Files you run, in the `Python` folder:

| File               | Purpose                                                       |
|--------------------|---------------------------------------------------------------|
| HydraulicModel.py  | Runs one simulation; prints, graphs or saves the results      |
| CompareToMatlab.py | Compares the Python results with the stored Matlab results    |
| FitKinetics.py     | Fits time constants to the simulations                        |
| Reproduce.py       | Makes the manuscript's figures and tables, and checks its numbers |

Files those scripts use. You do not run these, but you can edit them to change the model:

| File           | Purpose                                                                          |
|----------------|----------------------------------------------------------------------------------|
| Protocols.py   | The list of simulations: length and intensity of each stage                      |
| PipeFlows.py   | The equation for the flow through each pipe                                      |
| Metabolites.py | How fast each tank level changes, given the flows                                |
| Fluxes.py      | Converts the flows to mL per second for reporting                                |
| Ode15s.py      | Solves the equations over time with SciPy, in place of Matlab's `ode15s`         |
| Indices.py     | The position of each tank in the lists of numbers                                |

Other files:

| File or folder                | Purpose                                                           |
|-------------------------------|-------------------------------------------------------------------|
| requirements.txt              | The packages that Getting Started installs                        |
| .vscode/launch.json           | The menu of runs for VS Code                                      |
| Matlab/Flux, Matlab/Power     | The original Matlab code (.m) and its stored results (.xlsx)      |
| Matlab/Reproduce.m            | Does the same as Reproduce.py, from the Matlab code               |
| Matlab/NoExcel, Matlab/Octave | Let Reproduce.m run without Excel, and in Octave                  |
| ManuscriptValues.csv          | The numbers printed in the manuscript, which both scripts check   |
| results                       | What the two scripts write; safe to delete                        |
| Matlab/Flux/LoadingFlux.xlsx  | Model parameters for the flux model (column H); Python reads this |
| Matlab/Power/LoadingPower.xlsx| Model parameters for the power model (column H); Python reads this |

To try different parameters, change column H of a Loading file, save it, and run a simulation again. Keep a copy of
the original: the comparison with Matlab only makes sense with the original values. Python does not read the starting
tank levels from these files; `XO` in HydraulicModel.py sets them.

Each entry in Protocols.py names the Matlab script it copies. Running one of those scripts by itself needs Matlab
and Excel, and overwrites the stored results. Reproduce.m (below) needs neither and leaves them alone.


## 3. Reproducing the manuscript

Figure and table numbers refer to the June 2026 draft.

One command makes every figure and table that comes from the model. In Python (about 30 seconds):

    cd Python
    python Reproduce.py

From the Matlab code (about 2 minutes), in Matlab or in GNU Octave, a free program that runs Matlab code
(https://octave.org/download):

    cd Matlab
    Reproduce

Neither needs Excel, and neither changes the stored workbooks. They write to `results/python` and `results/matlab`:

- the figures (.png) and tables (.csv);
- `Checks.csv`: each number the manuscript prints, beside the model's. "match" means they agree to the printed digits,
  "last digit" means the last digit is off by one, and "DIFFERS" means more than that;
- `workbooks` (Matlab only): what each script would have written to its Excel workbook, as .csv files.

Both print a summary and list the numbers that differ. When the manuscript changes, update ManuscriptValues.csv.

The scripts do not cover the parts that are not simulation results: Figure 1, Tables 1-6, and Supplemental Data S1, S2, S3a
and S8c. They redraw the data, not the manuscript's exact artwork.

The table below lists the simulation behind each item.

| Manuscript                 | Simulation                         | Calculation needed afterwards       |
|----------------------------|------------------------------------|-------------------------------------|
| Figure 6 (fuel selection)  | ProExFlux6min                      | RQ                                  |
| Figure 7                   | ProExFlux3min                      | none (use --plot)                   |
| Table 7                    | ProExFlux3min                      | OxPhos conductance                  |
| Table 8                    | ProExFlux3min, last row            | fuel power, P_MITO                  |
| Table 9A, 9B               | ProExFlux3min, ProExFlux3minNoCHO  | P_MITO                              |
| Figures 12, 13             | Vmax90secFlux                      | differences between tank levels     |
| Table 11                   | Vmax90secFlux                      | P_MITO, P_CK, efficiency            |
| Figures 14, 15             | Vmax90secFlux                      | power; time constants               |
| Figures 16, 17             | Vmax90secPower                     | power; time constants               |
| Table 12A, 12B             | KineticsFlux, KineticsPower        | time constants                      |
| Supplemental Data S6       | ProExFlux6min                      | none                                |
| Supplemental Data S7       | ProExFlux3min, last row            | fuel power, P_MITO, efficiency      |
| Supplemental Data S8b      | S8bFlux                            | P_MITO                              |
| Supplemental Data S9a, S9b | Vmax90secFlux, Vmax90secPower      | time constants                      |
| Supplemental Data S9c      | KineticsFlux, KineticsPower        | time constants, ON and OFF          |

Calculations, using the printed values (flows in mL/sec, levels in m):

    RQ              = (0.7*Jbox + Jpdh) / (Jbox + Jpdh)
    P_MITO (W)      = Jva * ATP * 9806 / 1000000
    P_CK (W)        = Jck * ATP * 9806 / 1000000
    Fuel power (W)  = Jbox * 8.1 * 9806 / 1000000   for fat
                      Jpdh * 10  * 9806 / 1000000   for carbohydrate

    Efficiency      = power reaching the ATP tank / (that power + power lost in the drop to the ATP tank)

    Conductance of a pipe (nG) = flow * 1000 / (9806 * (level before the pipe - level after it))
    OxPhos conductance (nG)    = 1 / (1/(Cbox + Cpdh) + 1/Cetc + 1/Cva)

For the time constants (tau), run FitKinetics.py.

We checked the Python results with Python 3.12, using SciPy 1.11.4 with NumPy 1.26.4, and SciPy 1.18.1 with
NumPy 2.5.5. Other versions may change the last digits.


## 4. Known issues

### Differences between Python and Matlab

Except for Vmax90secPower, whose stored results are out of date (see below), the tank levels at the end of each stage,
and every flow except Jck, agree within 0.1%. These differences remain:

- **Jck near zero.** The creatine kinase flow is a very large conductance times a very small difference in level, and it
  falls almost to zero once exercise is steady. Tiny solver differences therefore become large percentages. 43 Jck
  values differ by more than 0.1%, but none by more than 0.09 mL/sec. The largest percentages are 99% (KineticsPower at
  720 sec, 0.011 mL/sec) and 11% (ProExFlux6min at 1440 sec, less than 0.000001 mL/sec).
- **Sprints.** Vmax90secFlux, BoltFlux and Vmax90secPower restart the solver every few seconds. Matlab and SciPy make
  slightly different errors at each restart, so flows differ by up to 1.2 mL/sec, which is less than 0.1% of the flow.
- **Solver versions.** A different SciPy version can change the sprint flows by about 0.1 mL/sec.

### Stored Matlab results

- **TODO: ExcelVmax90secPower.xlsx is out of date.** Vmax90secPower.m used exercise conductances during the rest period. It now
  uses resting conductances, like Vmax90secFlux.m, and so does the Python version. The workbook still holds results from
  before this change, so CompareToMatlab.py reports differences until someone runs Vmax90secPower.m again in Matlab.
- **Time labels in the ProExFlux workbooks.** Column A of these three workbooks does not belong to the tank levels beside
  it. Both 3 min workbooks contain the first 602 time labels of the 6 min workbook, exactly, and end at 900.14 sec in a
  900 sec simulation. The 6 min labels are also up to 0.5 sec off. The Matlab scripts wrote the times and the levels to
  different files. The scripts now write both to the same workbook, but the stored labels stay wrong until someone runs
  the scripts again in Matlab. The levels themselves are correct.
- **Jck at 180 sec in ExcelVmax90secPower.xlsx.** This cell holds the starting value of a curve fit (817), not solver
  output, and Jatp beside it includes that value. CompareToMatlab.py skips both.
- **E_ExcelDataPower_old.xlsx.** An earlier version of the power model script produced these results. Nothing uses them.
- **ExcelProExFlux.xlsx.** This holds only time labels from an earlier run. Nothing uses it now.

### Manuscript numbers that differ

Reproduce.py lists every one. Apart from the time constants in the next section and the values that follow from them:

- **S9c, peak Jck.** All 16 peaks differ, by 0.4 to 11%. We do not know which run they came from. The peak lasts only
  moments, so it also depends on the solver's time steps: Python and Octave differ from each other by up to 1.3%.
- **S8b, Jbox at 50, 75 and 100%.** Printed as 600, 899 and 1199; the model gives 602, 901 and 1201.
- **Table 8, CHO flow.** Printed as 890; the model gives 892, as in Table 9A.
- **Table 12, PCr0.** Three values differ by 0.0002 to 0.0012 m.

### Time constants

The authors used Excel's Solver to minimize the sum of squared errors between each simulation and a first-order
exponential. FitKinetics.py does the same with SciPy. Given the same data, it matches Solver to at least 5 digits
wherever the workbook's fit is up to date. These manuscript values differ:

| Fit                            | Manuscript | Python | Reason                                                        |
|--------------------------------|------------|--------|---------------------------------------------------------------|
| Vmax90secFlux, DGATP           | 16.5       | 14.9   | The sheet repeats the Jck tau instead of its own best fit     |
| Vmax90secFlux, Jck             | 16.5       | 18.1   | The sheet uses typed-in data that do not match the simulation |
| Vmax90secPower, Jva            | 29.4       | 27.0   | Fitted to a run with exercise conductances at rest            |
| Vmax90secPower, DGATP          | 22.0       | 21.6   | Fitted to a run with exercise conductances at rest            |
| KineticsFlux, first recovery   | 29.7       | 30.8   | The sheet's tau is not the best fit to its own data           |

**ON and OFF (Supplemental Data S9c).** The comparison depends on what is fitted. Fits to the creatine kinase flow (Jck)
agree with S9c: ON and OFF are similar in the flux model, and ON is slower in the power model, except after the mildest
stage, where they are equal. Fits to the PCR level, as in Table 12, give a faster ON than OFF in both models. The two
disagree because the responses are not exactly exponential: recovery has a slow tail, which affects the level more than
the flow. Do not compare a tau from one with a tau from the other.


## 5. Troubleshooting

- "python is not recognized", "command not found", or "No module named scipy" (or numpy, openpyxl): the terminal is not
  using the Python you set up. Follow "Set up script executions" in the HowTo. If that does not help:
  - VS Code: press Ctrl+Shift+P (Cmd+Shift+P on Mac), type "Python: Select Interpreter", and choose the one that
    mentions `.venv`. Then open a new terminal.
  - Anaconda: on Windows, make sure you opened Anaconda Prompt, not Command Prompt.
  - Any option: go to the folder that contains this README and run `python -m pip install -r requirements.txt` again.
- "py" or "python3" not found: install Python (Getting Started).
- "ensurepip is not available" (Ubuntu, Debian): run `sudo apt install python3-venv`, then create the environment again.
- "running scripts is disabled on this system" (Windows): you are using PowerShell. In VS Code, click the arrow beside
  the + in the terminal panel and choose Command Prompt. Otherwise, open Command Prompt.
- "the following arguments are required: protocol": add a simulation name to the options (in VS Code or Spyder, see
  "Set up script executions").
- "can't open file HydraulicModel.py": you are in the wrong folder. Go to the folder that contains this README, then `cd Python`.
- "Permission denied" when using --csv: close the file in Excel first.
- No graph window appears: use --csv and draw the graph in Excel.


## 6. License and citation

This project is available under the MIT License. See [LICENSE](LICENSE).

If you use this model in your research, please cite it. The citation details are in [CITATION.cff](CITATION.cff); on
GitHub, click "Cite this repository" to copy them.
