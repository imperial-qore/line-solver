classdef Matrix
    % MATLAB matrices <-> jline.util.matrix.Matrix and Java collections.
    % Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function matrix = arraylist_to_matrix(jline_matrix)
            if isempty(jline_matrix)
                matrix = [];
            else
                matrix = zeros(jline_matrix.size(), 1);
                for row = 1:jline_matrix.size()
                    matrix(row, 1) = jline_matrix.get(row-1);
                end
            end
        end

        function out = from_jline_matrix_list(jlist)
            % java.util.List<Matrix> -> 1-by-n cell of double matrices
            out = {};
            if isempty(jlist), return; end
            n = double(jlist.size());
            out = cell(1, n);
            for k = 1:n
                out{k} = JLINE.from_jline_matrix(jlist.get(k-1));
            end
        end

        function out = from_jline_matrixcell(jcell)
            % jline.util.matrix.MatrixCell -> 1-by-n cell of double matrices
            out = {};
            if isempty(jcell), return; end
            n = double(jcell.size());
            out = cell(1, n);
            for k = 1:n
                out{k} = JLINE.from_jline_matrix(jcell.get(k-1));
            end
        end

        function matrix = from_jline_matrix(jline_matrix)
            if isempty(jline_matrix)
                matrix = [];
            else
                matrix = zeros(jline_matrix.getNumRows(), jline_matrix.getNumCols());
                for row = 1:jline_matrix.getNumRows()
                    for col = 1:jline_matrix.getNumCols()
                        val = jline_matrix.get(row-1, col-1);
                        % No band around 1e8/3 here: the JAR carries the same
                        % Immediate constant (1/FineTol) as MATLAB, and a rate
                        % of 33333333.33 is a legitimate Exp(3e-8), e.g. three
                        % chained immediate demands in an LN layer.
                        if (val >= 2147483647 - 1) % Integer.MAX_VALUE with -1 tolerance
                            matrix(row, col) = Inf;
                        elseif (val <= -2147483648 + 1) % Integer.MIN_VALUE with +1 tolerance
                            matrix(row, col) = -Inf;
                        else
                            matrix(row, col) = val;
                        end
                    end
                end
            end
        end

        function jline_matrix = from_line_matrix(matrix)
            [rows, cols] = size(matrix);
            jline_matrix = jline.util.matrix.Matrix(rows, cols);
            for row = 1:rows
                for col = 1:cols
                    if matrix(row,col) ~= 0
                        jline_matrix.set(row-1, col-1, matrix(row, col));
                    end
                end
            end
        end

        function out = shift_idx(idxs)
            % Convert JLINE 0-based element (or call) indices to MATLAB 1-based
            % ones. Java marks "unset" with -1, which MATLAB spells as 0, so the
            % same +1 carries both. An empty input stays empty.
            out = idxs;
            if isempty(out)
                return;
            end
            out = out + 1;
        end

    end
end
