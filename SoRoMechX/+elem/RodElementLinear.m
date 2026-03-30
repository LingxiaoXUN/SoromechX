classdef RodElementLinear < elem.ElementBase
% ELEM.RODELEMENTLINEAR
% 线性应变 Cosserat rod 单元（每个单元一条 slope a，端点位姿在节点上）。
%
% 局部 DOF 布局（不考虑 BC）：
%   [ eta_i(6); eta_j(6); a_e(6) ]  共 18 维
% 其中：
%   - eta_i, eta_j 是端点节点的右乘 Lie 代数增量 DOF（与 State 中的 T 配合使用）
%   - a_e 是本单元的应变线性项（slope）
%
% getDofStructure 约定：
%   nodeIds      = [i, j]
%   nNodeDofs    = [6, 6]
%   nInternalDof = 6
%
% 依赖：
%   - topo.E(e,:)   : [i j] 端点节点索引
%   - topo.h(e)     : 单元长度
%   - material.K    : 6x6 刚度矩阵
%   - material.getXiNat(e) : 本单元自然应变 6x1
%   - params.a{e}   : 本单元的 slope 6x1
%   - alg.LinStrainNoCont.kernels(...) 提供 Gauss 点信息和导数矩阵
%   - alg.LinStrainNoCont.solveXiL(...) & alg.ConstStrain.solveXiC(...) 用于曲线重构（可视化）
%
% 注意：
%   - 本类不直接持有 material/params/state 引用，这些在装配和可视化接口中作为参数传入。

    properties (SetAccess = private)
        h       % 单元长度
        material   % struct 或小类，比如有 K, xiNat, section area 等
    end

    methods
        function obj = RodElementLinear(eId, topo, mat)
            % 构造函数
            %   eId : 元素在拓扑中的编号（1..Ne）
            %   topo: core.Topology 对象
            %
            % 本构造函数不会复制 topo，只存储需要的节点索引和长度。
            nodes = topo.E(eId, :);   % [i j]
            obj@elem.ElementBase(eId, nodes);
            obj.h = topo.h(eId);
            obj.material = mat;
        end

        function ndof = getLocalDofCount(obj)
            % 左节点 6 + 右节点 6 + slope 6
            ndof = 18;
        end

        function [nodeIds, nNodeDofs, nInternalDof] = getDofStructure(obj)
            % 对于线性应变 Cosserat rod：
            %   - 每个端点节点使用 6 个 DOF
            %   - 内部 DOF（slope）也是 6 维
            nodeIds      = obj.nodeIds;      % [i j]
            nNodeDofs    = [6, 6];
            nInternalDof = 6;
        end

        function [nodeManifolds, elemManifold] = getDofManifold(obj)
            maniSE3       = core.man.SE3Manifold();
            maniInt       = core.man.RnManifold(6);  % 内部 DOF 是 R^6

            nodeManifolds = {maniSE3; maniSE3};
            elemManifold  = maniInt;
        end

        function [P, type] = getVisualizationNodes(obj, state, params, nSamples)
            % 基于 CF4（线性应变 + 对易子修正）的 Cosserat rod 曲线重构。
            %
            % 输入：
            %   state   : core.State（提供各节点 T）
            %   params  : core.Params（提供每个单元的 slope a{e}）
            %   nSamples: 每个单元内部的采样点数
            %
            % 输出：
            %   P   : 3 x M 的采样点（包含左端点和内部点）
            %   type: "curve"
            if nargin < 4
                nSamples = 20;
            end

            eId   = obj.id;
            nodeI = obj.nodeIds(1);
            nodeJ = obj.nodeIds(2);
            he     = obj.h;

            Ti = state.getNodePoseSE3(nodeI);
            Tj = state.getNodePoseSE3(nodeJ);

            % 当前元素类型：本类为线性应变
            etype = "linear";

            % 取 slope a_e
            if isprop(params, 'a') && numel(params.a) >= eId && ~isempty(params.a{eId})
                a_e = params.a{eId};
            else
                error('RodElementLinear.getVisualizationNodes: params.a{%d} 未正确定义。', eId);
            end

            % 使用与旧 Visualizer 中 sampleElementCurveCF4 相同的 CF4 插值
            P = obj.sampleElementCurveCF4(Ti, Tj, etype, a_e, he, nSamples);  % 3 x (nSamples+1)

            type = "curve";
        end

    end

    methods (Access = private)
        function P = sampleElementCurveCF4(~, Ti, Tj, etype, a_e, he, Nsamp)
            % CF4 曲线采样：
            %   - 线性应变：使用 xiL, Delta + 对易子修正
            %   - 常应变：退化为 exp(s*xiC)
            % 输出 P : 3 x (Nsamp+1)（包含左端点 + Nsamp 子段）
            import se3.SE3.*

            P = zeros(3, Nsamp+1);
            P(:,1) = Ti(1:3,4);

            if etype == "linear"
                % 单次解线性应变参数（xiL、Delta），子段多次复用
                [xiL, ~, Delta, ~, ~] = alg.LinStrainNoCont.solveXiL(Ti, Tj, a_e, he);

                for k = 1:Nsamp
                    tau = k / Nsamp; 
                    s   = tau * he;
                    % CF4（含对易子）闭式：
                    % Omega = s*xiL + 0.5*s*(tau*Delta) + (s^2/12) * [xiL, tau*Delta]
                    Om = s*xiL + 0.5*s*(tau*Delta) + (s^2/12) * se3.SE3.ad(xiL) * (tau*Delta);
                    Tk = Ti * se3.SE3.exp(Om);
                    P(:,k+1) = Tk(1:3,4);
                end

            else % "constant" 等其它类型：退化为常应变指数推进
                [xiC, ~, ~] = alg.ConstStrain.solveXiC(Ti, Tj, he);
                for k = 1:Nsamp
                    tau = k / Nsamp; 
                    s   = tau * he;
                    Om  = s * xiC;    % 常应变子段：严格指数推进
                    Tk  = Ti * se3.SE3.exp(Om);
                    P(:,k+1) = Tk(1:3,4);
                end
            end
        end
    end

    methods (Static)
        function specs = getAttachedFields()
            % RODELEMENTCONST.GETATTACHEDFIELDS
            %
            % 声明本单元附属的“非作用场”：
            %   1) 位姿/配置场：field.RodConfigurationField
            %   2) （可选）应变场：field.RodStrainField
            %
            % 注意：这里只是声明“需要这些场类”，并不在这里 new 对象。

            specs(1).fieldClass = 'field.RodConfigurationField';
            specs(1).role       = 'config';

            % 如果你现在暂时不想自动管理 StrainField，可以先只留 config 这一条。
            specs(2).fieldClass = 'field.RodStrainField';
            specs(2).role       = 'strain';
        end
    end

end

