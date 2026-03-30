classdef BC < handle
%CORE.BC  Dirichlet boundary conditions on nodal increments (generic)
%
% 支持两种构造方式：
%   - BC(freeMaskMatrix) : dim x Nn logical/double，旧接口（dim=6）
%   - BC(freeMaskBlocks) : 1 x Nn cell，每个是 dim_j x 1 logical
%
% 语义：
%   - true  = 该分量自由
%   - false = 该分量被固定

    properties
        freeMask        % 旧的 matrix 形式（如果所有节点维度一致，就自动维护）
        freeMaskBlocks  % 1xNn cell, 每个是 logical(dim_j,1)
    end

    methods
        function obj = BC(mask)
            if nargin == 0 || isempty(mask)
                obj.freeMask       = [];
                obj.freeMaskBlocks = {};
                return;
            end

            if iscell(mask)
                % 新接口：cell array
                Nn = numel(mask);
                obj.freeMaskBlocks = cell(1,Nn);
                for j = 1:Nn
                    obj.freeMaskBlocks{j} = logical(mask{j}(:));
                end

                % 如果各节点维度相同，则构造一个矩阵视图 freeMask
                dims = cellfun(@numel, obj.freeMaskBlocks);
                if all(dims == dims(1))
                    dim = dims(1);
                    M   = false(dim, Nn);
                    for j = 1:Nn
                        M(:,j) = obj.freeMaskBlocks{j};
                    end
                    obj.freeMask = M;
                else
                    obj.freeMask = [];
                end
            else
                % 旧接口：matrix
                M = logical(mask);
                obj.freeMask = M;
                [dim, Nn] = size(M);
                obj.freeMaskBlocks = cell(1,Nn);
                for j = 1:Nn
                    obj.freeMaskBlocks{j} = M(:,j);
                end
            end
        end

        function m = getNodeMask(obj, nodeID)
            m = obj.freeMaskBlocks{nodeID};
        end

        function setNodeMask(obj, nodeID, mask)
            mask = logical(mask(:));
            obj.freeMaskBlocks{nodeID} = mask;

            % 同步到 matrix 视图（如果存在且维度一致）
            if ~isempty(obj.freeMask)
                dim = size(obj.freeMask,1);
                if numel(mask) ~= dim
                    error('BC:setNodeMask: dimension mismatch with legacy freeMask matrix.');
                end
                obj.freeMask(:, nodeID) = mask;
            end
        end

        function fixNode(obj, nodeID, mask)
            % mask(k)=true => 将该分量固定
            m = obj.freeMaskBlocks{nodeID};
            mask = logical(mask(:));

            if numel(mask) < numel(m)
                mask = [mask; false(numel(m)-numel(mask),1)];
            elseif numel(mask) > numel(m)
                error('BC.fixNode: mask 维度大于该节点 DOF 维度。');
            end

            m(mask) = false;
            obj.setNodeMask(nodeID, m);
        end

        function releaseNode(obj, nodeID, mask)
            % mask(k)=true => 将该分量释放为自由
            m = obj.freeMaskBlocks{nodeID};
            mask = logical(mask(:));

            if numel(mask) < numel(m)
                mask = [mask; false(numel(m)-numel(mask),1)];
            elseif numel(mask) > numel(m)
                error('BC.releaseNode: mask 维度大于该节点 DOF 维度。');
            end

            m(mask) = true;
            obj.setNodeMask(nodeID, m);
        end

        function [offsets, maps] = buildIndexMap(obj, Nn)
            % 通用版本（目前在新架构里基本不用，但保留）
            assert(numel(obj.freeMaskBlocks) == Nn, ...
                'BC.buildIndexMap: 节点数与 freeMaskBlocks 不一致。');
            maps    = cell(1,Nn);
            offsets = zeros(1,Nn);
            counter = 0;
            for j = 1:Nn
                mask = obj.freeMaskBlocks{j};
                loc  = find(mask).';
                n    = numel(loc);
                if n == 0
                    glob = [];
                else
                    glob = counter + (1:n);
                end
                maps{j} = struct('mask',mask,'loc',loc,'glob',glob(:));
                offsets(j) = counter;
                counter = counter + n;
            end
        end

    end
end

