# JRD-S sequence design

MATLAB code for the 16-word and 256-word JRD-S codebooks in *Joint Sequence-Set Design for Underwater Acoustic Sensing and Communications With Shaped-Waveform Ambiguity Control*.

Run [seq_design.m](seq_design.m) in MATLAB. The phase updates use Optimization Toolbox. The archived refinement used MATLAB R2023a with four computational threads. The script starts from the two archived initial matrices and writes its results to the MAT files in `result`.

| Location | Contents |
| --- | --- |
| [seq_design.m](seq_design.m) | Runs both designs and saves the two matrices |
| [config/design_config.m](config/design_config.m) | Construction grid, budgets, objective weights, and iteration limits |
| [config/initial_sequences.mat](config/initial_sequences.mat) | The two historical initial matrices before joint refinement |
| [fun](fun) | Phase refinement, shaped-waveform responses, and their derivatives |
| [result](result) | The frozen matrices used in the manuscript, supplied as the initial contents of this folder |

The 16-word design projects chip-phase updates, rescans the ambiguity grid, and selects the endpoint with the smallest worst metric-to-limit ratio. The 256-word design performs common row-phase refinement for transition efficiency, then uses that endpoint to initialize information refinement.

The supplied result files contain the exact matrices used in the manuscript. Running the design overwrites them. To load the supplied matrices in MATLAB, run these commands from the repository root.

    a = load(fullfile('result','N16.mat'),'JRD_S');
    b = load(fullfile('result','N256.mat'),'JRD_S');

The variable JRD_S has 255 rows and one column per codeword. The two files contain 16 and 256 codewords respectively. Columns are in the transmitter order and the entries are complex double chips with magnitude 1/sqrt(255).
