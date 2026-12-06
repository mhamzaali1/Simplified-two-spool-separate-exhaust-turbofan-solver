%% Generate input cases for single runs or parameter sweeps

function [inputs,names,values] = makeCases(p)

    % Identify all input parameters
    fields = fieldnames(p);
    names = {};     % Names of swept parameters
    values = {};    % Values assigned to each swept parameter

    % Check inputs
    for j = 1:numel(fields)
        v = p.(fields{j});

        % overall compressor not specified
        if strcmp(fields{j},'piTotalCore') && isempty(v)
            continue;
        end

        % check for real, finite inputs
        if (~isnumeric(v) || ~isreal(v) || ~isvector(v) ...
                || isempty(v) || any(~isfinite(v)))
            error('Input %s must be real values.',fields{j});
        end

        % multiple values are treated as a sweep
        if numel(v)>1
            names{end+1} = fields{j}; %#ok<AGROW>
            values{end+1} = v(:).';   %#ok<AGROW>
        end
    end

    % check conflict of total and HPC pressure ratio
    if ~isempty(p.piTotalCore) && numel(p.piHPC)>1
        error('Do not sweep piTotalCore and piHPC simultaneously.');
    end

    % single case, original input structure
    if isempty(names)
        inputs = {p};

    else
        % Total cases
        N = prod(cellfun(@numel,values));

        % Parameter combinations
        grid = cell(size(names));
        [grid{:}] = ndgrid(values{:});

        % Input structure for each combination
        inputs = cell(N,1);
        for k = 1:N
            q = p;

            % Sweep values for the current case
            for j = 1:numel(names)
                q.(names{j}) = grid{j}(k);
            end

            inputs{k} = q;
        end
    end

    % HPC pressure ratio if overall core PR is specified
    for k = 1:numel(inputs)
        q = inputs{k};

        if ~isempty(q.piTotalCore)
            % Overall core compressor PR = piLPC * piHPC
            % Invalid derived ratios are rejected by solveEngine
            q.piHPC = q.piTotalCore/q.piLPC;
        end

        inputs{k} = q;
    end
end

