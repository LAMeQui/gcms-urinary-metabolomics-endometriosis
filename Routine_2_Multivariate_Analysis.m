% Routine developed for the article submitted to the journal Metabolomics
% GC-MS profiling of the polar urinary metabolome identifies candidate biomarkers associated with endometriosis
% Supervisor: Prof. Dr. Murilo de Oliveira Souza
% PhD Student: Tayná de Oliveira Costa

% ------------------------------------------------------------------------
% MULTIVARIATE ANALYSIS
% ------------------------------------------------------------------------

% ------------------------------------------------------------------------
% PCA - BIOLOGICAL + QCs
% ------------------------------------------------------------------------
X_pca_tupa = X_tupa_curated';

% Names
sample_names_pca_tupa = cellstr(SamplesName_final_ordered(:));
feature_names_pca_tupa = features_curated(:);

% Class
% 1 = P
% 2 = N
% 3 = QC

y_pca_tupa = y_final_ordered(:);

% Checking 
fprintf('\n=====================================================\n');
fprintf('PCA TUPA APOS CURADORIA QC RSD\n');
fprintf('=====================================================\n');
fprintf('X: %d amostras x %d features\n', size(X_pca_tupa,1), size(X_pca_tupa,2));
fprintf('Y: %d amostras\n', numel(y_pca_tupa));
fprintf('Nomes das amostras: %d\n', numel(sample_names_pca_tupa));
fprintf('Nomes das features: %d\n', numel(feature_names_pca_tupa));
fprintf('\nP:  %d\n', sum(y_pca_tupa == 1));
fprintf('N:  %d\n', sum(y_pca_tupa == 2));
fprintf('QC: %d\n', sum(y_pca_tupa == 3));


if size(X_pca_tupa,1) ~= numel(y_pca_tupa)
    error(['ERRO: X possui %d linhas (amostras), mas Y possui %d elementos.'], ...
        size(X_pca_tupa,1), numel(y_pca_tupa));
end

if size(X_pca_tupa,1) ~= numel(sample_names_pca_tupa)
    error(['ERRO: X possui %d amostras, mas existem %d nomes de amostras.'], ...
        size(X_pca_tupa,1), numel(sample_names_pca_tupa));
end

if size(X_pca_tupa,2) ~= numel(feature_names_pca_tupa)
    error(['ERRO: X possui %d features, mas existem %d nomes de features.'], ...
        size(X_pca_tupa,2), numel(feature_names_pca_tupa));
end

fprintf('\nDimensoes conferidas: X, Y, amostras e features estao alinhados.\n');

% Pareto Scaling
cd(pretratPath);
[X_pareto_pca_tupa, ~] = pretrat(X_pca_tupa, [], {'pareto'});

cd(pcaGuiPath);
pca_gui;
% X_pareto_pca_tupa, y_pca_tupa, sample_names_pca_tupa, feature_names_pca_tupa

% ------------------------------------------------------------------------
% PCA - BATCH EFFECT
% ------------------------------------------------------------------------
X_batch_TUPA = double(X_tupa_curated');
sample_names_batch_TUPA = cellstr(SamplesName_final_ordered(:));
feature_names_batch_TUPA = features_curated(:);
y_batch_TUPA = batchID_loess(ord_final);
y_batch_TUPA = y_batch_TUPA(:);

batch_labels_pca_TUPA = strings(numel(y_batch_TUPA),1);
batch_labels_pca_TUPA(y_batch_TUPA == 1) = "Batch1";
batch_labels_pca_TUPA(y_batch_TUPA == 2) = "Batch2";
batch_labels_pca_TUPA(y_batch_TUPA == 3) = "Batch3";


% Checking
fprintf('\n=====================================================\n');
fprintf('PCA PARA AVALIACAO DO EFEITO DE BATCH - TUPA\n');
fprintf('=====================================================\n');
fprintf('Matriz:            %d amostras x %d features\n', size(X_batch_TUPA,1), size(X_batch_TUPA,2));
fprintf('Nomes de amostras: %d\n', numel(sample_names_batch_TUPA));
fprintf('Features:          %d\n', numel(feature_names_batch_TUPA));
fprintf('Valores de batch:  %d\n', numel(y_batch_TUPA));
fprintf('\nDistribuicao dos batches:\n');
fprintf('Batch 1: %d amostras\n', sum(y_batch_TUPA == 1));
fprintf('Batch 2: %d amostras\n', sum(y_batch_TUPA == 2));
fprintf('Batch 3: %d amostras\n', sum(y_batch_TUPA == 3));


if size(X_batch_TUPA,1) ~= numel(y_batch_TUPA)

    error(['X possui %d amostras, mas y_batch_TUPA possui %d elementos.'], ...
        size(X_batch_TUPA,1), numel(y_batch_TUPA));

end

if size(X_batch_TUPA,1) ~= numel(sample_names_batch_TUPA)

    error(['X possui %d amostras, mas existem %d nomes de amostras.'], ...
        size(X_batch_TUPA,1), numel(sample_names_batch_TUPA));

end

if size(X_batch_TUPA,2) ~= numel(feature_names_batch_TUPA)

    error(['X possui %d features, mas existem %d nomes de features.'], ...
        size(X_batch_TUPA,2), numel(feature_names_batch_TUPA));

end

fprintf('\nDimensoes conferidas: X, batches, amostras e features alinhados.\n');

% Pareto Scaling
cd(pretratPath);
[X_pareto_batch_TUPA, ~] = pretrat(X_batch_TUPA, [], {'pareto'});

cd(pcaGuiPath);
pca_gui;
%X_pareto_batch_TUPA, y_batch_TUPA, sample_names_batch_TUPA, feature_names_batch_TUPA

% ------------------------------------------------------------------------
% PLS-DA - ALL FEATURES
% ------------------------------------------------------------------------
X_PLSDA = double(X_tupa_curated');
y_PLSDA = y_final_ordered(:);

sample_names = SamplesName_final_ordered(:);
feature_names = features_curated(:);

% Only biological samples
maskPN = (y_PLSDA == 1) | (y_PLSDA == 2);

X_PLSDA = X_PLSDA(maskPN, :);
y_PLSDA = y_PLSDA(maskPN);
sample_names = sample_names(maskPN);

% Checking
fprintf('\n=====================================================\n');
fprintf('PLS-DA TUPA - P vs N\n');
fprintf('=====================================================\n');
fprintf('Amostras totais: %d\n', size(X_PLSDA,1));
fprintf('Classe P:        %d\n', sum(y_PLSDA == 1));
fprintf('Classe N:        %d\n', sum(y_PLSDA == 2));
fprintf('Features:        %d\n', size(X_PLSDA,2));
fprintf('=====================================================\n');


if size(X_PLSDA,1) ~= numel(y_PLSDA)
    error('Numero de amostras em X_PLSDA e y_PLSDA nao coincide.');
end

if size(X_PLSDA,2) ~= numel(feature_names)
    error('Numero de features em X_PLSDA e feature_names nao coincide.');
end

if any(y_PLSDA == 3)
    error('Ainda existem QCs na matriz da PLS-DA.');
end


% TRAINING AND TEST
cd(pretratPath);
[objetos, Xcal, Xtest, ycal, ytest] = caltestda(X_PLSDA, y_PLSDA, 70, 'k', [], {'none'});

% PARETO SCALING
mu_cal = mean(Xcal, 1);
sd_cal = std(Xcal, 0, 1);
pareto_scale = sqrt(sd_cal);
pareto_scale(pareto_scale == 0) = 1;
Xcalpareto  = (Xcal  - mu_cal) ./ pareto_scale;
Xtestpareto = (Xtest - mu_cal) ./ pareto_scale;

% CLASSIFICATION TOOLBOX
cd(classGuiPath);
class_gui;

% ------------------------------------------------------------------------
% PLS-DA - FEATURE SELECTION
% ------------------------------------------------------------------------
%Import matrix with feature selection
cd(basePath);
T_final = readtable('Final_FS.xlsx', ...
    'Sheet', 'Planilha1');
features_final = T_final{:,1};
SamplesName_final = T_final.Properties.VariableNames(2:end);
SamplesName_final = cellstr(SamplesName_final);

X_final = T_final{:,2:end};
X_final = double(X_final);
nSamples = numel(SamplesName_final);
classP_mask_final = false(1, nSamples);
classN_mask_final = false(1, nSamples);


for i = 1:nSamples

    name = SamplesName_final{i};

    if strncmpi(name, 'P', 1)
        classP_mask_final(i) = true;

    elseif strncmpi(name, 'N', 1)
        classN_mask_final(i) = true;
    end

end


y_final = nan(1, nSamples);
y_final(classP_mask_final) = 1;
y_final(classN_mask_final) = 2;

X_final = X_final';
y_final = y_final';

% Checking
fprintf('\nMATRIZ TUPA - FEATURE SELECTION\n');
fprintf('=====================================================\n');
fprintf('P:     %d amostras\n', sum(classP_mask_final));
fprintf('N:     %d amostras\n', sum(classN_mask_final));
fprintf('Total: %d amostras\n', numel(y_final));
fprintf('Matriz: %d features x %d amostras\n', size(X_final,2), size(X_final,1));
fprintf('=====================================================\n');

% TRAINING AND TEST
cd(pretratPath);
[objetos, Xcal, Xtest, ycal, ytest] = caltestda(X_final, y_final, 70, 'k', [], {'none'});

% PARETO SCALING
mu_cal = mean(Xcal, 1);
sd_cal = std(Xcal, 0, 1);
pareto_scale = sqrt(sd_cal);
pareto_scale(pareto_scale == 0) = 1;
Xcalpareto  = (Xcal  - mu_cal) ./ pareto_scale;
Xtestpareto = (Xtest - mu_cal) ./ pareto_scale;

% CLASSIFICATION TOOLBOX
cd(classGuiPath);
class_gui;


% ------------------------------------------------------------------------
% RANDOM FOREST - FEATURE SELECTION
% ------------------------------------------------------------------------
% IMPORT DATA
cd(basePath);
T_final = readtable('Final_FS.xlsx', ...
    'Sheet', 'Planilha1');

feature_names = T_final{:,1};
sample_names = T_final.Properties.VariableNames(2:end);
sample_names = cellstr(sample_names);
X_final = double(T_final{:,2:end})';
nSamples = numel(sample_names);
y_final = nan(nSamples,1);

for i = 1:nSamples
    if startsWith(sample_names{i}, 'P', 'IgnoreCase', true)
        y_final(i) = 1;
    elseif startsWith(sample_names{i}, 'N', 'IgnoreCase', true)
        y_final(i) = 2;
    else
        error('Amostra sem classificação P ou N: %s', sample_names{i});
    end
end


% TRAINING AND TEST
cd(pretratPath);
[objetos, Xcal, Xtest, ycal, ytest] = caltestda(X_final, y_final, 70, 'k', [], {'none'});

% PARETO SCALING
mu_cal = mean(Xcal, 1);
sd_cal = std(Xcal, 0, 1);
pareto_scale = sqrt(sd_cal);
pareto_scale(pareto_scale == 0) = 1;
Xcalpareto  = (Xcal  - mu_cal) ./ pareto_scale;
Xtestpareto = (Xtest - mu_cal) ./ pareto_scale;

%Checking
Xcal  = double(Xcalpareto);
Xtest = double(Xtestpareto);
ycal  = ycal(:);
ytest = ytest(:);
fprintf('Calibration set: %d samples x %d variables\n', size(Xcal,1), size(Xcal,2));
fprintf('Test set: %d samples x %d variables\n', size(Xtest,1), size(Xtest,2));
fprintf('Calibration classes: %s\n', mat2str(unique(ycal)'))
fprintf('Test classes: %s\n', mat2str(unique(ytest)'))


% SAVE FOLDER
Past2 = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Amostras_UFES\RandomForest';

if ~exist(Past2, 'dir')
    mkdir(Past2)
end

save(fullfile(Past2, 'model_Tayna.mat'), ...
    'Xcal', 'ycal', 'Xtest', 'ytest');

% RANDOM FOREST TOOLBOX PATH
rfPath = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Pacotes\RF_Classification';
cd(rfPath)

% RF SETTINGS
n1tree = 400;
options.Xpretreat   = {'none'}; 
options.leafs       = 50;
options.cv          = 10;
options.nrep        = 1;
options.partes      = 2;         
options.partes_perc = 40;         
options.SplitCri    = 'gdi';
options.PruneCrit   = 'impurity';
options.Categorical = [];
options.trees       = n1tree;
options.permutation = 0;
options.graficos    = 0;
options.graficoRF   = 1;
options.past2       = Past2;


% RUN RANDOM FOREST
tstart = tic;

fprintf('Random forest in progress...\n');
[model2, model] = rf_class5(Xcal, ycal, Xtest, ytest, options);
fprintf('Random forest concluded.\n');


model{1,1}.leafs
leaf_sizes = cellfun(@(x) x.leafs, model(:,1));

[min(leaf_sizes), median(leaf_sizes), max(leaf_sizes)]
tabulate(leaf_sizes)

% SAVE BASIC RF RESULTS
save(fullfile(Past2, 'RF_model_preprocessed.mat'), ...
    'model', 'model2', 'options', ...
    'Xcal', 'ycal', 'Xtest', 'ytest');


% VARIABLE FREQUENCY / IMPORTANCE
% If you have real variable names or m/z values, replace this axis
xaxis = 1:size(Xcal,2);

nvar = cell(1, numel(xaxis));
for ki = 1:numel(xaxis)
    nvar{1,ki} = num2str(xaxis(ki));
end

cut = 25; % frequency cutoff
[Var_imp.corte, Var_imp.var_trees, Var_imp.varisel, Var_imp.nvarsel] = identivar(xaxis, model, cut, nvar);

% Plot absolute frequency
figure(4)
stem(Var_imp.var_trees(:,1), Var_imp.var_trees(:,3), 'marker', 'none')
set(gca, 'xdir', 'reverse')
xlabel('Variable index', 'FontSize', 14)
ylabel('Absolute Frequency', 'FontSize', 14)
savefig(figure(4), fullfile(Past2, 'variaveis_frequencia.fig'))
%close(4)

% Highlight selected variables on average profile
varisel = Var_imp.varisel.xaxis_sel;

figure(5)
plot(xaxis, mean(Xcal, 1), 'b')
set(gca, 'xdir', 'reverse')
xlabel('Variable index', 'FontSize', 14)
ylabel('Mean scaled intensity', 'FontSize', 14)
hold on
vline(varisel, 'k:')
savefig(figure(5), fullfile(Past2, 'Variaveis2_FreqCorte.fig'))
%close(5)

% Plot relative frequency
figure(6)
stem(Var_imp.var_trees(:,1), Var_imp.var_trees(:,5), 'marker', 'none')
set(gca, 'xdir', 'reverse')
hold on
hline(Var_imp.corte, 'k:')
xlabel('Variable index', 'FontSize', 14)
ylabel('Relative Frequency', 'FontSize', 14)
savefig(figure(6), fullfile(Past2, 'variaveis_frequencia_relativa.fig'))
%close(6)

% Plot relative frequency + average profile
figure(8)
yyaxis right
plot(xaxis, mean(Xcal, 1), 'Color', [.8 .8 .8], 'LineWidth', 3)
set(gca, 'xdir', 'reverse')
hold on
xlabel('Variable index', 'FontSize', 14)
ylabel('Mean scaled intensity', 'FontSize', 14)

yyaxis left
plot(Var_imp.var_trees(:,1), Var_imp.var_trees(:,5), 'b', 'LineWidth', 2)
hold on
hline(Var_imp.corte, 'k:')
set(gca, 'xdir', 'reverse')
legend('Relative Frequency', 'Cutoff', 'Average profile')
xlabel('Variable index', 'FontSize', 14)
ylabel('Relative Frequency', 'FontSize', 14)
savefig(figure(8), fullfile(Past2, 'variaveis_Espectro_frequencia_relativa.fig'))
%close(8)

% Identify variables never selected
Var_imp.var_not = find(Var_imp.var_trees(:,2) == 0);
Var_imp.Var_not = Var_imp.var_trees(Var_imp.var_not,1);

if size(Var_imp.Var_not,1) >= (size(Xcal,2) * 0.3)
    beep;
    warning('A number >= 30%% of the original variables were never selected in this model.')
end

% Mark non-selected variables
figure(9)
plot(xaxis, mean(Xcal, 1), 'b')
set(gca, 'xdir', 'reverse')
xlabel('Variable index', 'FontSize', 14)
ylabel('Mean scaled intensity', 'FontSize', 14)
hold on
vline(Var_imp.Var_not, 'r:')
savefig(figure(9), fullfile(Past2, 'Variaveis_Nao_sorteadas.fig'))
%close(9)


% REGISTER MODEL TIME
model2.Time(1,1) = toc(tstart);
model2.Time(1,2) = floor(model2.Time(1,1) / 3600);
resto_segundos = rem(model2.Time(1,1), 3600);
model2.Time(1,3) = floor(resto_segundos / 60);
model2.Time(1,4) = rem(resto_segundos, 60);


% SAVE FINAL MODEL
save(fullfile(Past2, 'modelo_RF.mat'), ...
    'model', 'model2', 'Var_imp', ...
    'Xcal', 'ycal', 'Xtest', 'ytest', ...
    'options', 'n1tree', 'xaxis', 'nvar');

clc


% REOPEN SAVED MODEL
close all
clear model model2 Var_imp options n1tree xaxis nvar

disp('Opening saved RF model...')

Past1 = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Amostras_Ufes\RandomForest';
Past2 = Past1;

arquivo_modelo = fullfile(Past1, 'modelo_RF.mat');

if ~isfile(arquivo_modelo)
    error('File not found: %s', arquivo_modelo);
end

load(arquivo_modelo)


% CALIBRATION PROBABILITY AS IN-BAG
disp('CÃ?LCULO DE PROBABILIDADE CONJUNTO CALIBRAÃÃO COMO IN-BAG')

Treino_pred = zeros(size(ycal,1), size(model,1));
Treino_Real = zeros(size(ycal,1), size(model,1));

for kj = 1:size(model,1)
    inbag_row = model{kj,5};
    inbag_class = model{kj,2}.classPrevista;

    for ki = 1:size(ycal,1)
        for kn = 1:size(inbag_row,2)
            if ki == inbag_row(1,kn)
                Treino_Real(ki,kj) = inbag_class(kn,1);
                Treino_pred(ki,kj) = inbag_class(kn,2);
            end
        end
    end
end

train_out_model = zeros(size(ycal,1),1);
for ki = 1:size(Treino_Real,1)
    if all(Treino_Real(ki,:) == 0)
        train_out_model(ki,1) = ki;
    end
end
train_out_model = train_out_model(train_out_model > 0,1);

if size(train_out_model,1) >= 0.3 * size(ycal,1)
    beep;
    warning('HÃ¡ mais de 30%% de amostras ycal nÃ£o inseridas no modelo')
end

groups = unique(ycal);
Prob_train = zeros(size(ycal,1), size(groups,1));

for ki = 1:length(ycal)
    a1 = length(find(Treino_pred(ki,:) > 0));
    if a1 == 0
        continue
    end
    for kj = 1:size(groups,1)
        b1 = length(find(Treino_pred(ki,:) == groups(kj,1))) / a1;
        Prob_train(ki,kj) = b1;
    end
end

disp('***** Gerando grÃ¡fico Amostras CalibraÃ§Ã£o In-Bag *****')
target = graph_prob(ycal, Prob_train);
title('Calibration/In-Bag')
savefig(gcf, fullfile(Past2, 'Prob_Calibration_In-Bag.fig'))
close all


% CALIBRATION PROBABILITY AS OOB
disp('CÃ?LCULO DE PROBABILIDADE AMOSTRAS CALIBRAÃÃO COMO OOB')

TreinOOB_pred = model2.predp;

trainOOB_out_model = zeros(size(ycal,1),1);
for ki = 1:size(TreinOOB_pred,1)
    if all(TreinOOB_pred(ki,:) == 0)
        trainOOB_out_model(ki,1) = ki;
    end
end
trainOOB_out_model = trainOOB_out_model(trainOOB_out_model > 0,1);

if size(trainOOB_out_model,1) >= 0.3 * size(ycal,1)
    warning('HÃ¡ mais de 30%% de amostras ycal nÃ£o inseridas no modelo como OOB')
end

Prob_trainOOB = zeros(size(ycal,1), size(groups,1));
for ki = 1:length(ycal)
    a1 = length(find(TreinOOB_pred(ki,:) > 0));
    if a1 == 0
        continue
    end
    for kj = 1:size(groups,1)
        b1 = length(find(TreinOOB_pred(ki,:) == groups(kj,1))) / a1;
        Prob_trainOOB(ki,kj) = b1;
    end
end

disp('***** Gerando grÃ¡fico Amostras CalibraÃ§Ã£o Out-of-Bag *****')
graph_prob(ycal, Prob_trainOOB);
title('Calibration/Out-of-Bag')
savefig(gcf, fullfile(Past2, 'Prob_Calibration_OOB.fig'))
close all


% SUBPLOT IN-BAG + OOB
classes = unique(ycal);
disp('***** Gerando grÃ¡fico Amostras CalibraÃ§Ã£o In-Bag e Out-of-Bag *****')

c = hgload(fullfile(Past2, 'Prob_Calibration_In-Bag.fig'));
k = hgload(fullfile(Past2, 'Prob_Calibration_OOB.fig'));

figure
h(1) = subplot(2,1,1); title('Calibration/In-Bag')
h(2) = subplot(2,1,2); title('Calibration/Out-of-Bag')
xlabel('Samples', 'FontSize', 18);
ylabel(['Probability Class ', num2str(target)], 'FontSize', 18);

copyobj(allchild(get(c,'CurrentAxes')), h(1));
copyobj(allchild(get(k,'CurrentAxes')), h(2));

legend(arrayfun(@(x) ['Class ', num2str(x)], classes, 'UniformOutput', false), 'FontSize', 18);
savefig(gcf, fullfile(Past2, 'Prob_Calibration_InBag_and_OOB.fig'))
close all


% TEST PROBABILITY
disp('CÃ?LCULO PROBABILIDADE AMOSTRAS DE TESTE EXTERNO')

Test_pred = model2.predtest;

groups_test = unique(ytest);
Prob_test = zeros(size(ytest,1), size(groups_test,1));

for ki = 1:length(ytest)
    a1 = length(find(Test_pred(ki,:) > 0));
    if a1 == 0
        continue
    end
    for kj = 1:size(groups_test,1)
        b1 = length(find(Test_pred(ki,:) == groups_test(kj,1))) / a1;
        Prob_test(ki,kj) = b1;
    end
end

disp('***** Gerando grÃ¡fico Probabilidade Amostras Teste Externo *****')
target = graph_prob(ytest, Prob_test);
title('External Test')
savefig(gcf, fullfile(Past2, 'Prob_Test.fig'))
close all


% SUBPLOT IN-BAG / OOB / TEST
classes = unique(ycal);
disp('***** Gerando grÃ¡ficos CalibraÃ§Ã£o In-Bag; OOB e Teste Externo *****')

c = hgload(fullfile(Past2, 'Prob_Calibration_In-Bag.fig'));
k = hgload(fullfile(Past2, 'Prob_Calibration_OOB.fig'));
m = hgload(fullfile(Past2, 'Prob_Test.fig'));

figure
h(1) = subplot(3,1,1); title('Calibration/In-Bag')
h(2) = subplot(3,1,2); title('Calibration/Out-of-Bag')
h(3) = subplot(3,1,3); title('External Test')
xlabel('Samples', 'FontSize', 18);
ylabel(['Probability Class ', num2str(target)], 'FontSize', 18);

copyobj(allchild(get(c,'CurrentAxes')), h(1));
copyobj(allchild(get(k,'CurrentAxes')), h(2));
copyobj(allchild(get(m,'CurrentAxes')), h(3));

legend(arrayfun(@(x) ['Class ', num2str(x)], classes, 'UniformOutput', false), 'FontSize', 18);
savefig(gcf, fullfile(Past2, 'Prob_InBag_OOB_Test.fig'))
close all


% SAVE MODEL WITH PROBABILITIES
disp('Saving RF model with calculated probabilities...')

save(fullfile(Past2, 'modelo_RF.mat'), ...
    'model', 'model2', 'Var_imp', ...
    'Xcal', 'ycal', 'Xtest', 'ytest', ...
    'options', 'n1tree', 'xaxis', 'nvar', ...
    'Treino_pred', 'Treino_Real', 'TreinOOB_pred', 'Test_pred', ...
    'Prob_train', 'Prob_trainOOB', 'Prob_test', ...
    'train_out_model', 'trainOOB_out_model', 'target');

disp('Done.')



