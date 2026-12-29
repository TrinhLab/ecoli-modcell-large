case_root = fileparts(fileparts(mfilename('fullpath')));
prodnet = getfield(load(fullfile(case_root, 'prodnet-known-l-micro-glc.mat')), 'prodnet');
cd(fullfile(case_root, 'input', 'prod_models'));
for i = 1:length(prodnet.model_array)
    disp(i)
    model = prodnet.model_array(i);  % Extract the i-th model
    %model.genes = model.rxns;
    model.proteins = model.genes;
    model.rxns = cellfun(@strtrim, model.rxns, 'UniformOutput', false);
    model.mets = cellfun(@strtrim, model.mets, 'UniformOutput', false);

    %model.subSystems = cellfun(@strtrim, model.subSystems, 'UniformOutput', false);
    %model.subSystems(cellfun(@isempty, model.subSystems)) = {'Heterologous pathway'};
    %model.subSystems = cellfun(@strtrim, model.subSystems, 'UniformOutput', false);

    % Ensure all entries are cell arrays of strings
    for j = 1:length(model.subSystems)
        if ~iscell(model.subSystems{j})
            model.subSystems{j} = cellstr(model.subSystems{j});
        end
        % Replace invalid entries (e.g., numbers) with empty strings
        model.subSystems{j} = cellfun(@(x) num2str(x), model.subSystems{j}, 'UniformOutput', false);
    end
    filename = sprintf('iML1515_%s', string(prodnet.prod_id(i)));  % Generate unique filename
    writeCbModel(model, 'format', 'SBML', 'fileName', filename);
    %model = readCbModel(filename);
    %writeCbModel(model, 'format', 'SBML', 'fileName', filename);
end
