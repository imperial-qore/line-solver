classdef Matrix
    % MATLAB matrices <-> numpy arrays and Python sequences. Part of the
    % PYLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        %% ---- Marshalling helpers ----

        function pyarr = from_line_matrix(matrix)
            % FROM_LINE_MATRIX  MATLAB double matrix -> numpy ndarray.
            np = py.importlib.import_module('numpy');
            if isempty(matrix)
                pyarr = np.zeros(py.tuple({int32(0), int32(0)}));
                return
            end
            [rows, cols] = size(matrix);
            % Build a nested Python list to avoid ambiguous auto-conversion,
            % then let numpy assemble the 2-D array.
            rowsCell = cell(1, rows);
            for r = 1:rows
                rowsCell{r} = py.list(num2cell(double(matrix(r, :))));
            end
            pyarr = np.array(py.list(rowsCell));
            % Preserve column-vector / row-vector shape when a singleton dim.
            if rows == 1 || cols == 1
                % ndarray METHOD, not np.reshape: MATLAB resolves a py.module
                % function whose name it also owns (reshape, zeros, ...) to its
                % own builtin, which then rejects the py.tuple shape.
                pyarr = pyarr.reshape(py.tuple({int32(rows), int32(cols)}));
            end
        end

        function matrix = from_pyline_matrix(pyarr)
            % FROM_PYLINE_MATRIX  numpy ndarray / scalar -> MATLAB double.
            if isa(pyarr, 'py.NoneType')
                matrix = [];
                return
            end
            np = py.importlib.import_module('numpy');
            matrix = double(np.asarray(pyarr, pyargs('dtype', 'float64')));
        end

        function v = pySeries(x)
            % V = PYSERIES(X)
            % One native 1-D series as a MATLAB row vector, WITHOUT crossing
            % the buffer protocol.
            %
            % `double(numpy_array)` binds MATLAB's own libmwbuffer, and inside
            % the embedded interpreter that import can fail outright --
            % "ImportError: PyCapsule_Import could not import module
            % libmwbuffer", raised where a transient should have been. It is
            % also dtype-sensitive: this interpreter warns that its numpy has
            % "broken support" for longdouble, and a series carrying one
            % converts for `t` and dies for `metric` in the same call. Going
            % through `tolist()` hands MATLAB native Python floats and no
            % buffer at all, so neither failure is reachable. A caller that
            % already has a plain list (the native getters return either) is
            % served by the same path.
            if isa(x, 'py.NoneType')
                v = [];
                return
            end
            if any(strcmp(methods(x), 'tolist'))
                x = x.tolist();
            end
            c = cell(py.list(x));
            v = zeros(1, numel(c));
            for k = 1:numel(c)
                v(k) = double(c{k});
            end
        end

        function v = asRow(v)
            % ASROW  A per-class result as a row vector, [] when absent.
            % setResult* stores what it is given, so an empty here is what
            % CLEARS a stale value from an earlier solve on the same model.
            if ~isempty(v)
                v = v(:)';
            end
        end

        function c = pyStringColumn(T, name)
            % PYSTRINGCOLUMN  pandas column of str -> column cell of char.
            vals = cell(py.list(T.get(name).tolist()));
            c = cell(numel(vals), 1);
            for i = 1:numel(vals)
                c{i} = char(vals{i});
            end
        end

        function v = pyNumericColumn(T, name)
            % PYNUMERICCOLUMN  pandas column of float -> column double vector.
            v = PYLINE.from_pyline_matrix(T.get(name).to_numpy());
            v = v(:);
        end

        function names = pyNameList(pyval)
            % PYNAMELIST  A native LQN struct name vector -> column cellstr.
            % The native struct stores it as a numpy array of str, whose first
            % entry is the empty index-0 placeholder.
            raw = cell(py.list(py.list(pyval)));
            names = cell(numel(raw), 1);
            for k = 1:numel(raw)
                names{k} = char(py.str(raw{k}));
            end
        end

    end
end
