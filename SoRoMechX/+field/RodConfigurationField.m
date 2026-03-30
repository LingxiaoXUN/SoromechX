classdef RodConfigurationField < handle
    % FIELD.RODCONFIGURATIONFIELD
    %
    % 作用：
    %   - 在 Cosserat rod 上定义一个“配置场”，
    %     即在每个单元上，根据全局自由度（DOFState），
    %     计算沿杆长参数 s ∈ [0, h] 的 SE(3) 配置 T(s)。
    %
    % 特点：
    %   - 这是一个纯“评估场”（evaluation field），
    %     不参与残差 / 刚度的装配。
    %   - 支持：
    %       * 常应变单元 elem.RodElementConst：T(s) = Ti * exp(ξ_c s)
    %       * 线应变单元 elem.RodElementLinear：使用 LinStrainNoCont 的 CF4 曲线
    %
    % 用法示例：
    %
    %   cfgField = field.RodConfigurationField(1:topo.Ne);
    %
    %   eId      = 3;
    %   elem     = elementsG{eId};      % elem.RodElementConst / Linear
    %   T_list   = cfgField.evalElementConfig(elem, topoG, dofState, 20);
    %   % T_list 为 4x4x(Nsamp+1) 的 SE(3) 序列
    %
    %   % 若只需要中心线位置：
    %   P = squeeze(T_list(1:3,4,:));   % 3x(Nsamp+1)

    properties
        elemIds    % 本配置场作用的局部单元编号集合（可选，不强制使用）
    end

    methods
        function obj = RodConfigurationField(elemIds)
            if nargin < 1
                elemIds = [];
            end
            obj.elemIds = elemIds(:).';
        end

        % -------------------------------------------------------------
        %  计算“单元上的配置曲线”：s ∈ [0, h] → T(s)
        % -------------------------------------------------------------
        function T_list = evalElementConfig(obj, elem, topo, dofState, nSamples, mode_dexp)
            % EVAL_ELEMENT_CONFIG
            %
            % 输入：
            %   elem      : 某个 rod 单元（elem.RodElementConst / elem.RodElementLinear）
            %   topo      : core.Topology（至少包含 E, h）
            %   dofState  : core.DOFState（统一自由度容器）
            %   nSamples  : 内部采样点个数（默认 20）
            %   mode_dexp : 常应变用的 dexp 模式（默认 'ad4'，目前只传下去用于兼容）
            %
            % 输出：
            %   T_list : 4x4x(Ns+1) 的 SE(3) 序列，
            %            包含两端点，总共有 Ns+1 个点：
            %              s = 0, h/Ns, 2h/Ns, ..., h

            if nargin < 5 || isempty(nSamples)
                nSamples = 20;
            end
            if nargin < 6 || isempty(mode_dexp)
                mode_dexp = 'ad4'; %#ok<NASGU> % 目前只是占位，ConstStrain 内部用
            end

            import alg.ConstStrain
            import alg.LinStrainNoCont
            import se3.SE3

            eId   = elem.id;
            nodes = topo.E(eId,:);    % [i, j]
            i     = nodes(1);
            j     = nodes(2);
            h     = topo.h(eId);

            % 从 DOFState 读取端点位姿
            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            % ========== 不同单元类型的 ξ(s) 重构 ==========
            if isa(elem, 'elem.RodElementConst')
                % ---- 常应变：严格使用 ConstStrain 的 ξ_c 重构 ----
                [xiC, ~, ~] = ConstStrain.solveXiC(Ti, Tj, h);

                % 常应变的配置：T(s) = Ti * exp(s * xiC)
                Ns = nSamples;
                T_list = zeros(4,4,Ns+1);
                T_list(:,:,1) = Ti;
                for k = 1:Ns
                    s  = (k / Ns) * h;
                    Tk = Ti * SE3.exp(xiC * s);
                    T_list(:,:,k+1) = Tk;
                end

            elseif isa(elem, 'elem.RodElementLinear')
                % ---- 线应变：使用 LinStrainNoCont + CF4 曲线 ----
                %
                % a_e: 该单元的内部 DOF（线应变 slope），通过通用接口获取
                a_e = dofState.getElementInternal(eId);

                Ns = nSamples;
                T_list = zeros(4,4,Ns+1);
                T_list(:,:,1) = Ti;

                % 单次解线性应变参数（xiL、Delta），子段多次复用
                [xiL, ~, Delta, ~, ~] = LinStrainNoCont.solveXiL(Ti, Tj, a_e, h);

                % CF4 曲线采样：
                %   Omega(s,tau) = s*xiL + 0.5*s*(tau*Delta) + (s^2/12) * [xiL, tau*Delta]
                %   其中 [·,·] 通过 SE3.ad 表示对易子
                for k = 1:Ns
                    tau = k / Ns;
                    s   = tau * h;

                    Om = s * xiL ...
                        + 0.5 * s * (tau * Delta) ...
                        + (s^2 / 12) * SE3.ad(xiL) * (tau * Delta);

                    Tk = Ti * SE3.exp(Om);
                    T_list(:,:,k+1) = Tk;
                end

            else
                error('RodConfigurationField: 仅支持 Cosserat rod 元素（Const / Linear），当前为 %s。', ...
                    class(elem));
            end
        end

        % -------------------------------------------------------------
        %  只要中心线位置（便于画图）
        % -------------------------------------------------------------
        function P = evalElementCenterline(obj, elem, topo, dofState, nSamples, mode_dexp)
            if nargin < 6 || isempty(mode_dexp)
                mode_dexp = 'ad4';
            end
            % 返回 3x(Ns+1) 的 xyz 坐标
            T_list = obj.evalElementConfig(elem, topo, dofState, nSamples, mode_dexp);
            Ns = size(T_list, 3);
            P  = zeros(3, Ns);
            for k = 1:Ns
                P(:,k) = T_list(1:3,4,k);
            end
        end

        function [nodeIds, fNodeWorld] = computeNodalGravity(obj, topo, elements, gWorld)
            % COMPUTENODALGRAVITY  计算本配置场覆盖的 rod 单元在节点上的等效重力（世界系）
            %
            % [nodeIds, fNodeWorld] = obj.computeNodalGravity(topo, elements, gWorld)
            %
            % 输入：
            %   topo     : core.Topology（至少包含 E, h, Nn）
            %   elements : {elem.ElementBase}，与 topo 对应的 element 列表
            %   gWorld   : 3x1，世界系重力向量
            %
            % 输出：
            %   nodeIds    : Nk x 1，本配置场实际作用到的局部节点编号
            %   fNodeWorld : Nk x 3，对应节点的世界系等效重力 [fx, fy, fz]
            %
            % 说明：
            %   - 目前采用“每个 rod 单元为直杆、均布重力”的一致节点载荷近似：
            %       m_e = rho * A * h_e
            %       f_i = f_j = 0.5 * m_e * gWorld
            %   - 要求每个 rod element 的 material 至少包含：
            %       mat.A   : 截面面积
            %       mat.rho : 体密度（质量密度）
            %   - 若缺少 A 或 rho，该单元的重力会被忽略，并给出一次 warning。

            % --- 输入规整 ---
            if nargin < 4 || isempty(gWorld)
                gWorld = [0; 0; -9.81];
            end
            g = gWorld(:);     % 3x1

            Nn = topo.Nn;
            F  = zeros(Nn, 3); % 每行一个节点的世界系力

            % 使用本配置场覆盖的 elemIds；若为空，则默认全局所有单元
            elemIds_ = obj.elemIds;

            % 只给第一次缺参数的情况打印 warning，避免刷屏
            missingWarned = false;

            % --- 遍历本场负责的 rod 单元 ---
            for k = 1:numel(elemIds_)
                eId = elemIds_(k);      % 全局单元编号
                elem = elements{eId};

                % 只处理 rod 单元（Const / Linear），其他类型直接跳过
                if ~(isa(elem, 'elem.RodElementConst') || isa(elem, 'elem.RodElementLinear'))
                    continue;
                end

                % 拿拓扑：两个端点节点 + 单元长度
                nodes = topo.E(eId, :);     % [i, j]
                he    = topo.h(eId);        % 标量长度

                % 取材料参数：A, rho
                mat = elem.material;

                hasM = isfield(mat, 'mPerLength');

                if ~(hasM)
                    if ~missingWarned
                        warning('RodConfigurationField: 部分 rod 单元的 material 缺少 M，已忽略其重力贡献。');
                        missingWarned = true;
                    end
                    continue;
                end
                
                mPerLength = mat.mPerLength;
                % 单元质量与等效节点力（世界系）
                m_e = mPerLength * he;          % 单元总质量
                f_e = 0.5 * m_e * g;         % 3x1，每个端点一半

                % 累加到两个端点节点
                i = nodes(1);
                j = nodes(2);

                F(i, :) = F(i, :) + f_e.';
                F(j, :) = F(j, :) + f_e.';
            end

            % 只返回真正有重力的节点
            mask    = any(F ~= 0, 2);
            nodeIds = find(mask);
            fNodeWorld = F(nodeIds, :);
        end

    end
end
