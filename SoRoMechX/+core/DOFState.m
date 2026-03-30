classdef DOFState < handle
    % CORE.DOFSTATE
    %
    % 统一封装：
    %   - 节点上的流形自由度
    %   - 单元内部的参数自由度
    %
    % 不再区分 State / Params，对外只有 DOFState。

    properties
        % ---------- 尺寸 ----------
        nNodes    (1,1) double {mustBeInteger, mustBeNonnegative}
        nElements (1,1) double {mustBeInteger, mustBeNonnegative}

        % ---------- 节点 DOF ----------
        % 每个节点一个 manifold（SE3, R^n, ...）
        nodeManifolds   % {nNodes x 1} cell of core.man.ManifoldBase
        % 每个节点当前配置（类型由 manifold 决定）
        nodeConfig      % {nNodes x 1} cell

        % ---------- 单元内部 DOF ----------
        % 每个单元内部 DOF 的 manifold（通常是 R^k，没有内部 DOF 就留空 []）
        elemManifolds   % {nElements x 1} cell of core.man.ManifoldBase or []
        % 每个单元内部 DOF 当前值（列向量，如果没有内部 DOF 就是 []）
        elemInternal    % {nElements x 1} cell
    end

    methods
        function obj = DOFState(nNodes, nElements)
            if nargin == 0; return; end
            obj.nNodes      = nNodes;
            obj.nElements   = nElements;
            obj.nodeManifolds  = cell(nNodes,1);
            obj.nodeConfig     = cell(nNodes,1);
            obj.elemManifolds  = cell(nElements,1);
            obj.elemInternal   = cell(nElements,1);
        end

        %% ===== 节点 DOF =====
        function setNodeManifold(obj, nodeId, mani)
            obj.nodeManifolds{nodeId} = mani;
            obj.nodeConfig{nodeId}    = mani.identity();
        end

        function q = getNodeConfig(obj, nodeId)
            q = obj.nodeConfig{nodeId};
        end

        function setNodeConfig(obj, nodeId, q)
            obj.nodeConfig{nodeId} = q;
        end

        function T = getNodePoseSE3(obj, nodeId)
            % 约定：SE3Manifold 的配置就是 4x4 变换矩阵
            T = obj.nodeConfig{nodeId};
        end

        function dim = getNodeDim(obj, nodeId)
            % GETNODEDIM  返回节点 nodeId 的 DOF 维度
            %
            % 约定：
            %   - 若该节点未挂任何 manifold（mani=[]），则认为 dim = 0，
            %     即“纯几何节点 / 无自由度”。
            %
            mani = obj.nodeManifolds{nodeId};
            if isempty(mani)
                dim = 0;
            else
                dim = mani.dim;
            end
        end

        %% ===== 单元内部 DOF =====
        function defineElementInternal(obj, elemId, mani)
            % mani = [] 表示没有内部 DOF（比如常应变单元）
            obj.elemManifolds{elemId} = mani;
            if isempty(mani)
                obj.elemInternal{elemId} = [];
            else
                obj.elemInternal{elemId} = zeros(mani.dim,1);
            end
        end

        function a = getElementInternal(obj, elemId)
            a = obj.elemInternal{elemId};
        end

        function setElementInternal(obj, elemId, a)
            obj.elemInternal{elemId} = a;
        end

        function dim = getElementInternalDim(obj, elemId)
            mani = obj.elemManifolds{elemId};
            if isempty(mani)
                dim = 0;
            else
                dim = mani.dim;
            end
        end
    end
end
