classdef RodInternalForceField < field.FieldBase
    % FIELD.RODINTERNALFORCEFIELD
    %
    % 统一处理 Cosserat rod 的“内力场”（静态弹性力），
    % 同时支持：
    %   - elem.RodElementConst  （常应变单元）
    %   - elem.RodElementLinear（线应变单元）
    %
    % 角色：
    %   - 这是一个参与装配的 force field（继承 FieldBase），
    %   - 被 AssemblerField 遍历，用于装配内部弹性力/刚度。
    %
    % 依赖：
    %   - DOFState        ：提供节点位姿 + 线应变单元的 slope a_e
    %   - RodStrainField  ：在高斯点上评估 ξ_q 和 S_q
    %   - elem.material   ：每个单元自己的材料参数，需至少包含：
    %                       mat.K    : 6x6  截面刚度矩阵
    %                       mat.xiNat: 6x1  自然应变向量（该单元的 ξ_nat）
    %
    % 局部 DOF 排列约定：
    %   - 常应变单元： [eta_i(6); eta_j(6)]         -> ndof = 12
    %   - 线应变单元： [eta_i(6); eta_j(6); a_e(6)] -> ndof = 18
    %   StrainField 在内部按这个顺序构造 S_q。
    properties
        
    end

    methods
        function obj = RodInternalForceField(elemIds)
            % elemIds : 本场作用的局部单元编号集合（1..Ne_local）
            if nargin < 1
                elemIds = [];
            end

            % 第二个参数 elemClass 现在只作为备注/文档用，
            % 我们统一写成 'mixed-rod' 表示既可处理 Const/Linear。
            obj@field.FieldBase(elemIds);
        end

        function [Re, Ke] = computeElementContribution(~, elem, topo, dofState, mode_dexp)
            % 针对单个 rod 单元（Const 或 Linear）计算局部残差/刚度。
            %
            % 输入：
            %   elem      : elem.RodElementConst / elem.RodElementLinear
            %   topo      : core.Topology（提供 E, h）
            %   dofState  : core.DOFState（统一自由度容器）
            %   mode_dexp : 'ad4' / 'exact'（可选）
            %
            % 输出：
            %   Re, Ke    : 单元局部坐标下的残差/刚度
            %
            if nargin < 5 || isempty(mode_dexp)
                mode_dexp = 'ad4';
            end

            % 类型检查：只接受 rod 单元
            if ~(isa(elem, 'elem.RodElementConst') || isa(elem, 'elem.RodElementLinear'))
                error('RodInternalForceField: 仅支持 elem.RodElementConst / elem.RodElementLinear，当前为 %s。', ...
                      class(elem));
            end

            import field.RodStrainField

            eId = elem.id; %#ok<NASGU>  % 目前不再用 eId 查 material，仅保留以防调试需要

            % 1) 用 StrainField 在高斯点上统一算 ξ_q、S_q 和权重 wq
            %    StrainField 内部会根据 elem 类型自动选择 ConstStrain / LinStrainNoCont。
            [Xi_q, wq, S_q] = RodStrainField().evalElementGauss(elem, topo, dofState, mode_dexp);

            % 2) 从 element.material 里取材料刚度 / 自然应变
            mat = elem.material;
            if isempty(mat)
                error('RodInternalForceField: elem.material 为空，请在构造元素时正确设置材料参数。');
            end

            % 约定：mat.K (6x6), mat.xiNat (6x1)
            try
                Kmat  = mat.K;      % 6x6
            catch
                error('RodInternalForceField: elem.material 必须包含字段/属性 K (6x6)。');
            end

            try
                xiNat = mat.xiNat;  % 6x1
            catch
                error('RodInternalForceField: elem.material 必须包含字段/属性 xiNat (6x1)。');
            end

            % 3) 装配局部 Re, Ke
            ndof = size(S_q{1}, 2);         % 常应变:12, 线应变:18
            Re   = zeros(ndof,1);
            Ke   = zeros(ndof,ndof);

            Nq = numel(wq);
            for q = 1:Nq
                w   = wq(q);
                xiq = Xi_q(:,q);            % 6x1
                dxi = xiq - xiNat;          % 6x1

                S = S_q{q};                 % 6 x ndof

                % 标准 Galerkin 公式
                Re = Re + w * (S.' * (Kmat * dxi));
                Ke = Ke + w * (S.' * Kmat * S);
            end
        end
    end
end
