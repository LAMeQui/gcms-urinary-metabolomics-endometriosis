% Routine developed for the article submitted to the journal Metabolomics
% GC-MS profiling of the polar urinary metabolome identifies candidate biomarkers associated with endometriosis
% Supervisor: Prof. Dr. Murilo de Oliveira Souza
% PhD Student: Tayná de Oliveira Costa

% ------------------------------------------------------------------------
% METABOLOMICS DATA PROCESSING
% ------------------------------------------------------------------------
% ------------------------------------------------------------------------
% PATHWAYS
% ------------------------------------------------------------------------
basePath        = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Amostras_UFES';
msdialFile      = 'Area_0_20268271958';
injOrderFile    = 'injection order _ urine.xlsx';
injOrderSheet   = 'Planilha1';

pretratPath     = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Pacotes\Tutorial-PLS-DA-Quimiometria-master';
pcaGuiPath      = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Pacotes\pca_toolbox\pca_toolbox_1.5';
classGuiPath    = 'C:\Users\tayna\OneDrive\Documentos\MATLAB\Pacotes\classification_toolbox_6.0';

% ------------------------------------------------------------------------
% READING MS-DIAL FILE
% ------------------------------------------------------------------------
cd(basePath);
T = readtable(msdialFile, 'Delimiter', '\t');

featureRows = 6:906;
sampleCols  = 29:116;

sampleNameRow = 5;
classRow      = 1;
fileTypeRow   = 2;

featureCol = 5;
massCol    = 4;
rtCol      = 2;

Xraw = T{featureRows, sampleCols};
X = localCellToDouble(Xraw);

SamplesName = T{sampleNameRow, sampleCols};
SamplesName = localToCellstrRow(SamplesName);

classRaw = T{classRow, sampleCols};
class = localCellToDouble(classRaw);
class = class(:)';

fileType = T{fileTypeRow, sampleCols};
fileType = localToCellstrRow(fileType);

features = T{featureRows, featureCol};
features = localToCellstrColumn(features);

mass = T{featureRows, massCol};
rt   = T{featureRows, rtCol};

mass = localCellToDouble(mass);
rt   = localCellToDouble(rt);

fprintf('\nArquivo MS-DIAL lido com sucesso.\n');
fprintf('Matriz inicial: %d features x %d amostras\n', size(X,1), size(X,2));

% ------------------------------------------------------------------------
% CREATING MASKS
% ------------------------------------------------------------------------
[blankMask, qcMask, classP_mask, classN_mask] = localCreateMasks(SamplesName, fileType);

localCheckAlignment(X, SamplesName, qcMask, classP_mask, classN_mask, blankMask, ...
    'Apos leitura inicial');

fprintf('\nResumo inicial das amostras:\n');
fprintf('Classe P: %d\n', sum(classP_mask));
fprintf('Classe N: %d\n', sum(classN_mask));
fprintf('QC:       %d\n', sum(qcMask));
fprintf('Blank:    %d\n', sum(blankMask));

% ------------------------------------------------------------------------
% MANUAL FEATURE CURATION
% ------------------------------------------------------------------------
%Features removed: artifacts, contaminants, xenobiotics, and metabolites related to medications and diet

rowsToRemove_curated = [ ...
    3 5 6 7 8 9 10 11 14 15 18 19 21 23 25 27 28 30 32 35 36 37 38 41 ...
    43 44 45 46 49 50 51 52 53 54 61 62 63 64 65 66 67 68 69 71 72 73 ...
    74 78 80 83 85 87 89 92 93 95 103 107 108 109 111 126 127 136 142 ...
    147 148 151 152 154 156 157 159 160 162 165 173 181 183 184 189 190 ...
    194 195 196 197 198 201 202 203 209 210 211 212 215 220 223 224 226 ...
    234 238 240 241 242 245 248 251 253 254 255 257 258 262 263 264 265 ...
    270 272 274 284 291 294 296 301 303 307 308 310 312 322 325 326 328 ...
    329 330 340 342 349 352 358 369 372 378 384 393 395 397 401 402 403 ...
    405 412 417 421 423 430 438 439 445 446 448 449 450 455 456 458 464 ...
    466 467 476 477 487 489 490 494 498 500 503 507 508 509 513 517 527 ...
    531 535 546 551 555 591 592 594 599 612 620 622 627 632 635 636 642 ...
    646 654 657 658 659 661 663 665 666 669 677 679 682 688 691 693 709 ...
    710 719 721 729 730 732 734 737 740 741 744 745 746 747 749 751 752 ...
    755 756 757 758 760 761 763 766 767 768 770 773 776 777 778 779 781 ...
    782 785 786 789 791 793 795 796 797 798 801 802 805 806 811 813 818 ...
    821 824 825 826 828 829 835 842 843 844 845 846 848 852 854 859 866 ...
    868 869 870 872 874 875 876 878 879 881 882 883 885 886 887 890 891 ...
    892 893 894 895 897 898 899 900 901 ...
];

rowsToRemove_curated = unique(rowsToRemove_curated);
rowsToRemove_curated(rowsToRemove_curated < 1) = [];
rowsToRemove_curated(rowsToRemove_curated > size(X,1)) = [];

fprintf('\nFeatures removidas na curadoria manual:\n');
disp(features(rowsToRemove_curated));

if ~isempty(rowsToRemove_curated)
    X(rowsToRemove_curated, :) = [];
    features(rowsToRemove_curated) = [];
    mass(rowsToRemove_curated) = [];
    rt(rowsToRemove_curated) = [];
end

fprintf('\nApos curadoria manual de features: %d features\n', size(X,1));

% ------------------------------------------------------------------------
% FILTERING FEATURES
% ------------------------------------------------------------------------
classP  = X(:, classP_mask);
classN  = X(:, classN_mask);
X_QC    = X(:, qcMask);
X_blank = X(:, blankMask);

if isempty(X_blank)
    error('Nenhum branco foi identificado. Verifique fileType ou nomes das amostras.');
end

% Parameters
presenceCutoffBio = 0.70;
presenceCutoffQC  = 0.50;
blankFactor       = 5;
defaultThreshold  = 100;

% Threshold based on blank samples
blankMean = nanmean(X_blank, 2);
presenceThreshold = blankFactor * blankMean;
presenceThreshold(presenceThreshold == 0 | isnan(presenceThreshold)) = defaultThreshold;

% Filter 1 - Presence >= 70% in at least one group
presenceP = sum(classP > repmat(presenceThreshold, 1, size(classP,2)), 2) ./ size(classP,2);
presenceN = sum(classN > repmat(presenceThreshold, 1, size(classN,2)), 2) ./ size(classN,2);
keep_presence = (presenceP >= presenceCutoffBio) | (presenceN >= presenceCutoffBio);

% Filter 2 - Blank/sample
sampleMean = nanmean([classP classN], 2);
keep_blank = sampleMean > blankFactor * blankMean;

% Filter 3 - Presence >= 50% in QCs
presenceQC = sum(X_QC > repmat(presenceThreshold, 1, size(X_QC,2)), 2) ./ size(X_QC,2);
keep_qc = presenceQC >= presenceCutoffQC;

% Final matrix
keep = keep_presence & keep_blank & keep_qc;

X_filtered        = X(keep, :);
features_filtered = features(keep);
mass_filtered     = mass(keep);
rt_filtered       = rt(keep);

fprintf('\nResumo da filtragem inicial:\n');
fprintf('Features originais:               %d\n', size(X,1));
fprintf('Aprovadas no filtro de presenca:  %d\n', sum(keep_presence));
fprintf('Aprovadas no filtro de branco:    %d\n', sum(keep_blank));
fprintf('Aprovadas no filtro de QC:        %d\n', sum(keep_qc));
fprintf('Features apos todos os filtros:   %d\n', size(X_filtered,1));

% ------------------------------------------------------------------------
% READING THE ANALYTICAL/BATCH ORDER
% ------------------------------------------------------------------------ 
injTable = readtable(injOrderFile, 'Sheet', injOrderSheet);
injTable.Properties.VariableNames = matlab.lang.makeValidName(injTable.Properties.VariableNames);

requiredColumns = {'Nome', 'Ordem', 'Batch'};
for c = 1:numel(requiredColumns)
    if ~ismember(requiredColumns{c}, injTable.Properties.VariableNames)
        disp('Colunas encontradas no arquivo de ordem analÃ­tica:');
        disp(injTable.Properties.VariableNames');
        error(['Coluna obrigatÃ³ria ausente: ' requiredColumns{c}]);
    end
end

excelNames  = localToCellstrColumn(injTable.Nome);
injOrderAll = localVectorToDouble(injTable.Ordem);
batchAll    = localVectorToDouble(injTable.Batch);

[tf, loc] = ismember(SamplesName(:), excelNames(:));

if ~all(tf)
    disp('Amostras nao encontradas no arquivo de ordem analitica:');
    disp(SamplesName(~tf)');
    error('Erro de correspondencia: algumas amostras nao foram encontradas na ordem analitica.');
end

injOrder = injOrderAll(loc);
batchID  = batchAll(loc);

injOrder = double(injOrder(:)');
batchID  = double(batchID(:)');

fprintf('\nOrdem analitica pareada com sucesso.\n');

% ------------------------------------------------------------------------
% MATRIX FOR QC-BASED CORRECTION: BIOLOGICAL + QCs
% ------------------------------------------------------------------------
bioQCmask = classP_mask | classN_mask | qcMask;
bioQCmask = bioQCmask(:)';

X_loess_input     = X_filtered(:, bioQCmask);
SamplesName_loess = SamplesName(bioQCmask);
injOrder_loess    = injOrder(bioQCmask);
batchID_loess     = batchID(bioQCmask);
qcMask_loess      = qcMask(bioQCmask);

validMask = ~isnan(batchID_loess) & ~isnan(injOrder_loess);

X_loess_input     = X_loess_input(:, validMask);
SamplesName_loess = SamplesName_loess(validMask);
injOrder_loess    = injOrder_loess(validMask);
batchID_loess     = batchID_loess(validMask);
qcMask_loess      = qcMask_loess(validMask);

nloess = numel(SamplesName_loess);

sortTable = table((1:nloess)', batchID_loess', injOrder_loess', ...
    'VariableNames', {'OrigIdx', 'Batch', 'Order'});

sortTable = sortrows(sortTable, {'Batch', 'Order'});
ord = sortTable.OrigIdx';

X_loess_input     = X_loess_input(:, ord);
SamplesName_loess = SamplesName_loess(ord);
injOrder_loess    = injOrder_loess(ord);
batchID_loess     = batchID_loess(ord);
qcMask_loess      = qcMask_loess(ord);

globalOrder = 1:numel(SamplesName_loess);

localCheckAlignment(X_loess_input, SamplesName_loess, qcMask_loess, ...
    false(1,numel(SamplesName_loess)), false(1,numel(SamplesName_loess)), ...
    false(1,numel(SamplesName_loess)), 'Antes do loess');

fprintf('\nMatriz para loess: %d features x %d injeções biologicas/QC\n', ...
    size(X_loess_input,1), size(X_loess_input,2));
fprintf('Numero de QCs usados no loess: %d\n', sum(qcMask_loess));

% ------------------------------------------------------------------------
% QC-BASED LOESS CORRECTION (INTRA-BATCH)
% ------------------------------------------------------------------------
X_loess = X_loess_input;
X_fit = nan(size(X_loess_input));

span = 0.4;
uniqueBatches = unique(batchID_loess(~isnan(batchID_loess)));

for i = 1:size(X_loess_input, 1)

    for b = uniqueBatches

        batchMask   = (batchID_loess == b);
        qcBatchMask = batchMask & qcMask_loess;

        x_batch = injOrder_loess(batchMask);
        y_batch = X_loess_input(i, batchMask);

        x_qc = injOrder_loess(qcBatchMask);
        y_qc = X_loess_input(i, qcBatchMask);

        validQC = ~isnan(y_qc) & y_qc > 0;

        if sum(validQC) >= 3
            x_qc_valid = x_qc(validQC);
            y_qc_valid = y_qc(validQC);

            [x_qc_valid, sortIdx] = sort(x_qc_valid);
            y_qc_valid = y_qc_valid(sortIdx);

            win = max(3, min(length(y_qc_valid), round(span * length(y_qc_valid))));
            y_fit_qc = smoothdata(y_qc_valid, 'loess', win);
            y_fit_all = interp1(x_qc_valid, y_fit_qc, x_batch, 'linear', 'extrap');

        elseif sum(validQC) == 2
            x_qc_valid = x_qc(validQC);
            y_qc_valid = y_qc(validQC);

            [x_qc_valid, sortIdx] = sort(x_qc_valid);
            y_qc_valid = y_qc_valid(sortIdx);

            y_fit_all = interp1(x_qc_valid, y_qc_valid, x_batch, 'linear', 'extrap');

        else
            X_loess(i, batchMask) = y_batch;
            X_fit(i, batchMask) = nan;
            continue
        end

        minFit = 0.1 * median(y_qc_valid, 'omitnan');
        y_fit_all(y_fit_all < minFit) = minFit;

        y_batch = y_batch(:)';
        y_fit_all = y_fit_all(:)';

        X_loess(i, batchMask) = y_batch ./ y_fit_all;
        X_fit(i, batchMask) = y_fit_all;
    end
end

fprintf('QC-based loess correction completed.\n');

% ------------------------------------------------------------------------
% INTER-BATCH CORRECTION AFTER LOESS
% ------------------------------------------------------------------------
X_interbatch = X_loess;

uniqueBatches = unique(batchID_loess(~isnan(batchID_loess)));

for i = 1:size(X_loess, 1)

    qc_feature = X_loess(i, qcMask_loess);
    validQC = ~isnan(qc_feature) & qc_feature > 0;

    if sum(validQC) >= 2

        qc_feature_valid = qc_feature(validQC);
        global_ref = median(qc_feature_valid, 'omitnan');

        for b = uniqueBatches

            batchMask = (batchID_loess == b);
            qcBatchMask = qcMask_loess & batchMask;

            qc_batch_values = X_loess(i, qcBatchMask);
            qc_batch_values = qc_batch_values(~isnan(qc_batch_values) & qc_batch_values > 0);

            if ~isempty(qc_batch_values)

                batch_ref = median(qc_batch_values, 'omitnan');

                if batch_ref > 0
                    correctionFactor = global_ref / batch_ref;
                    X_interbatch(i, batchMask) = X_loess(i, batchMask) * correctionFactor;
                end
            end
        end
    end
end

fprintf('Inter-batch alignment completed.\n');
diff_matrix = X_interbatch - X_loess;
fprintf('Diferença máxima loess vs inter-batch: %.6g\n', max(abs(diff_matrix(:))));
fprintf('Diferença média loess vs inter-batch: %.6g\n', nanmean(abs(diff_matrix(:))));

% ------------------------------------------------------------------------
% EXPORT SAMPLES TO EXCEL (TO TUPA)
% ------------------------------------------------------------------------
X_interbatch = double(X_interbatch);

varNames = matlab.lang.makeValidName(SamplesName_loess);
varNames = matlab.lang.makeUniqueStrings(varNames);

T_export = array2table(X_interbatch, 'VariableNames', varNames);

features_filtered = features_filtered(:);

for i = 1:numel(features_filtered)
    if isnumeric(features_filtered{i})
        features_filtered{i} = num2str(features_filtered{i});
    elseif isempty(features_filtered{i})
        features_filtered{i} = '';
    end
end

features_filtered = cellstr(features_filtered);

T_export = addvars(T_export, features_filtered, ...
    'Before', 1, 'NewVariableNames', 'Feature');

T_info = table((1:numel(SamplesName_loess))', SamplesName_loess(:), ...
    'VariableNames', {'InjectionPosition','SampleName'});

cd(basePath);
fileName = 'Loess_corrected_bio.xlsx';

if exist(fileName, 'file')
    delete(fileName);
end

writetable(T_export, 'Loess_corrected_bio.xlsx', 'Sheet', 'Loess_Bio');
writetable(T_info, 'Loess_corrected_bio.xlsx', 'Sheet', 'Sample_Info');

% ------------------------------------------------------------------------
% IMPORT TUPA MATRIX
% ------------------------------------------------------------------------
T_final = readtable('Loess_corrected_bio.xlsx', ...
    'Sheet', 'Loess_Bio_Final');

features_final = T_final{:,1};
SamplesName_final = T_final.Properties.VariableNames(2:end);
SamplesName_final = cellstr(SamplesName_final);

% TUPA-normalized matrix
X_final = T_final{:,2:end};
X_final = double(X_final);

nSamples = numel(SamplesName_final);

classP_mask_final  = false(1, nSamples);
classN_mask_final  = false(1, nSamples);
classQC_mask_final = false(1, nSamples);

for i = 1:nSamples

    name = SamplesName_final{i};

    if strncmpi(name, 'QC', 2)
        classQC_mask_final(i) = true;

    elseif strncmpi(name, 'P', 1)
        classP_mask_final(i) = true;

    elseif strncmpi(name, 'N', 1)
        classN_mask_final(i) = true;
    end
end


y_final = nan(1, nSamples);

y_final(classP_mask_final)  = 1;
y_final(classN_mask_final)  = 2;
y_final(classQC_mask_final) = 3;

ord_final = [find(classP_mask_final), ...
             find(classN_mask_final), ...
             find(classQC_mask_final)];

X_final_ordered = X_final(:, ord_final);
SamplesName_final_ordered = SamplesName_final(ord_final);
y_final_ordered = y_final(ord_final);

classP_mask_final_ordered  = (y_final_ordered == 1);
classN_mask_final_ordered  = (y_final_ordered == 2);
classQC_mask_final_ordered = (y_final_ordered == 3);

%Checking
fprintf('Final matrix loaded and ordered successfully.\n');
fprintf('P samples:  %d\n', sum(classP_mask_final));
fprintf('N samples:  %d\n', sum(classN_mask_final));
fprintf('QC samples: %d\n', sum(classQC_mask_final));
fprintf('Total:      %d\n', nSamples);

% ------------------------------------------------------------------------
% QC DIAGNOSTICS - LOESS AND TUPA
% ------------------------------------------------------------------------
featureExample = 1;

if featureExample <= size(X_loess_input,1)

    qc_values_before = X_loess_input(featureExample, qcMask_loess);
    qc_values_after = X_loess(featureExample, qcMask_loess);

    fprintf('\nDiagnostico da feature %d:\n', featureExample);
    fprintf('STD dos QCs antes do loess: %.6g\n', std(qc_values_before, 'omitnan'));
    fprintf('STD dos QCs apos loess:     %.6g\n', std(qc_values_after, 'omitnan'));

    figure;
    plot(globalOrder(qcMask_loess), X_loess_input(featureExample, qcMask_loess), 'o');
    hold on;
    plot(globalOrder, X_fit(featureExample,:), '-');
    xlabel('Global injection order');
    ylabel('Intensity');
    title('QC-based loess correction');
    hold off;

end


%QC RSD BEFORE LOESS
qcMeanBefore = mean(X_loess_input(:, qcMask_loess), 2, 'omitnan');
qcStdBefore = std(X_loess_input(:, qcMask_loess), 0, 2, 'omitnan');
qcRsdBefore = 100 .* qcStdBefore ./ qcMeanBefore;

%QC RSD AFTER LOESS
qcMeanAfter = mean(X_loess(:, qcMask_loess), 2, 'omitnan');
qcStdAfter = std(X_loess(:, qcMask_loess), 0, 2, 'omitnan');
qcRsdAfter = 100 .* qcStdAfter ./ qcMeanAfter;

%QC RSD AFTER TUPA
qcMask_TUPA = classQC_mask_final_ordered(:)';

if numel(qcMask_TUPA) ~= size(X_final_ordered,2)
    error('Erro: classQC_mask_final_ordered possui %d elementos, mas X_final_ordered possui %d amostras.', numel(qcMask_TUPA), size(X_final_ordered,2));
end

fprintf('\nNumero de QCs na matriz TUPA: %d\n', sum(qcMask_TUPA));

qcMeanTUPA = mean(X_final_ordered(:, qcMask_TUPA), 2, 'omitnan');
qcStdTUPA = std(X_final_ordered(:, qcMask_TUPA), 0, 2, 'omitnan');
qcRsdTUPA = 100 .* qcStdTUPA ./ qcMeanTUPA;
qcRsdTUPA(isinf(qcRsdTUPA)) = NaN;

fprintf('\n=====================================================\n');
fprintf('DIAGNOSTICO DE QC\n');
fprintf('=====================================================\n');
fprintf('QC RSD mediano antes do loess: %.2f %%\n', median(qcRsdBefore, 'omitnan'));
fprintf('QC RSD mediano apos loess:     %.2f %%\n', median(qcRsdAfter, 'omitnan'));
fprintf('QC RSD mediano apos TUPA:       %.2f %%\n', median(qcRsdTUPA, 'omitnan'));
fprintf('=====================================================\n');

%-------------------------------------------------------------------------
% FEATURES WITH QC RSD > 30% AND NEW MATRIX
% ------------------------------------------------------------------------
rsdLimit = 30;

qcRsdTUPA(isinf(qcRsdTUPA)) = NaN;

badFeatureMask = qcRsdTUPA > rsdLimit;
badFeatureIdx  = find(badFeatureMask);
badFeatureIdx_col = badFeatureIdx(:);

goodFeatureMask = ~badFeatureMask;

fprintf('\nFeatures com QC RSD > %.1f %% apos TUPA: %d\n', ...
    rsdLimit, numel(badFeatureIdx));

badQC_RSD_Table = table( ...
    badFeatureIdx_col, ...
    features_filtered(badFeatureIdx_col), ...
    mass_filtered(badFeatureIdx_col), ...
    rt_filtered(badFeatureIdx_col), ...
    qcRsdBefore(badFeatureIdx_col), ...
    qcRsdAfter(badFeatureIdx_col), ...
    qcRsdTUPA(badFeatureIdx_col), ...
    'VariableNames', {'FeatureIndex_CurrentMatrix', 'FeatureName', 'Mass', 'RT', ...
    'RSD_Before_LOESS', 'RSD_After_LOESS', 'RSD_After_TUPA'});

disp(badQC_RSD_Table)

nFeaturesCurrent   = size(X_final_ordered,1);
nFeaturesRemoved   = numel(badFeatureIdx);
nFeaturesRemaining = sum(goodFeatureMask);

fprintf('\n=====================================================\n');
fprintf('Features atuais: %d\n', nFeaturesCurrent);
fprintf('Features removidas (QC RSD > %.1f%%): %d\n', ...
    rsdLimit, nFeaturesRemoved);
fprintf('Features restantes na matriz curada: %d\n', ...
    nFeaturesRemaining);

% New matrix
X_tupa_curated          = X_final_ordered(goodFeatureMask, :);
X_interbatch_curated   = X_interbatch(goodFeatureMask, :);
X_loess_curated       = X_loess(goodFeatureMask, :);
X_loess_input_curated = X_loess_input(goodFeatureMask, :);

features_curated = features_filtered(goodFeatureMask);
mass_curated     = mass_filtered(goodFeatureMask);
rt_curated       = rt_filtered(goodFeatureMask);

qcRsdBefore_curated = qcRsdBefore(goodFeatureMask);
qcRsdAfter_curated  = qcRsdAfter(goodFeatureMask);
qcRsdTUPA_curated    = qcRsdTUPA(goodFeatureMask);

fprintf('\nNova matriz X_TUPA_curated criada: %d features x %d amostras\n', ...
    size(X_tupa_curated,1), size(X_tupa_curated,2));


