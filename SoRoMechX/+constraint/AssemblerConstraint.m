classdef AssemblerConstraint
% CONSTRAINT.ASSEMBLERCONSTRAINT
% 负责把多个 ConstraintBase 对象装配成全局 C, J, lambda 向量，
% 并提供将 δlambda 散射回各个约束对象的工具（DOFState 版本）。
%
% 约定：
%   - 每个约束 cobj 继承自 constraint.ConstraintBase，至少实现：
%       * getDimension()      : 返回约束维数 m_i
%       * evaluate(dofState, dofMan) :
%             [Ci, Ji]，其中 Ci 为 m_i x 1，Ji 为 m_i x nFree 的稀疏矩阵
%       * 属性 lambda         : m_i x 1 的拉格朗日乘子

    methods (Static)
        function [Cglob, Jglob] = assemble(constraints, dofState, dofMan)
            % assemble  —  约束装配（基于 DOFState）
            %
            % constraints : cell array of constraint.ConstraintBase
            % dofState    : core.DOFState（全局）
            % dofMan      : core.DOFManager
            %
            % 输出：
            %   Cglob : M x 1，所有约束拼接后的 C
            %   Jglob : M x nFreeDOF，所有约束拼接后的 J（vertcat 之后的总雅可比）

            if isempty(constraints)
                Cglob = zeros(0,1);
                Jglob = sparse(0, dofMan.getTotalDofs());
                return;
            end

            nCons = numel(constraints);
            mList = zeros(nCons,1);
            for k = 1:nCons
                mList(k) = constraints{k}.getDimension();
            end
            M     = sum(mList);
            nFree = dofMan.getTotalDofs();

            Cglob   = zeros(M,1);
            Jblocks = cell(nCons,1);

            offset = 0;
            for k = 1:nCons
                cobj = constraints{k};
                m    = mList(k);

                % 每个约束自己基于 dofState + dofMan 计算 Ci, Ji
                [Ci, Ji] = cobj.evaluate(dofState, dofMan);  % Ci: m x 1, Ji: m x nFree
                if numel(Ci) ~= m
                    error('AssemblerConstraint: 约束 %d 的维度与 getDimension() 不一致。', k);
                end

                Cglob(offset + (1:m)) = Ci(:);
                Jblocks{k}            = Ji;

                offset = offset + m;
            end

            % 垂直拼接所有 J_i
            Jglob = vertcat(Jblocks{:});
            if size(Jglob,2) ~= nFree
                error('AssemblerConstraint: Jglob 列数与自由 DOF 总数不一致。');
            end
        end

        function lambdaGlob = collectLambda(constraints)
            % 把所有约束对象内部的 lambda_i 拼成一个全局 λ 向量
            if isempty(constraints)
                lambdaGlob = zeros(0,1);
                return;
            end
            nCons = numel(constraints);
            mList = zeros(nCons,1);
            for k = 1:nCons
                mList(k) = constraints{k}.getDimension();
            end
            M = sum(mList);

            lambdaGlob = zeros(M,1);
            offset     = 0;
            for k = 1:nCons
                m  = mList(k);
                li = constraints{k}.lambda;
                if numel(li) ~= m
                    error('AssemblerConstraint.collectLambda: 约束 %d 的 lambda 维度错误。', k);
                end
                lambdaGlob(offset + (1:m)) = li(:);
                offset = offset + m;
            end
        end

        function applyDeltaLambda(constraints, deltaLambdaGlob)
            % 将求解得到的 δlambda 全局向量拆分并加到每个约束对象的 lambda 上
            if isempty(constraints)
                return;
            end
            nCons = numel(constraints);
            mList = zeros(nCons,1);
            for k = 1:nCons
                mList(k) = constraints{k}.getDimension();
            end
            M = sum(mList);
            if numel(deltaLambdaGlob) ~= M
                error('AssemblerConstraint.applyDeltaLambda: δlambda 维度与约束总维度不匹配。');
            end

            offset = 0;
            for k = 1:nCons
                m  = mList(k);
                dl = deltaLambdaGlob(offset + (1:m));
                constraints{k}.lambda = constraints{k}.lambda + dl;
                offset = offset + m;
            end
        end

    end
end

