classdef AssemblerField
    % CORE.ASSEMBLERFIELD
    % 基于 Scene + Field 分组的装配器（内部能量部分，field 驱动版）。
    %
    % 现在支持两种类型的 FieldBase 子类：
    %   1) element-based 场（如内部弹性力）：
    %        - fld.elemIds 非空
    %        - 需要实现：
    %              [Re_full, Ke_full] = fld.computeElementContribution(elem, topo, dofState, mode_dexp)
    %        - Assembler 使用 DOFManager.getElementDofMap(elem) 做 DOF 装配
    %
    %   2) node-based 场（如节点外力场）：
    %        - fld.nodeIds 非空（为该 SceneObject 内部的“局部节点编号”）
    %        - 需要实现：
    %              [Rloc, Kloc] = fld.computeNodeContribution(localNodeId, dofState, globalNodeId)
    %        - Assembler 直接用 DOFManager.nodeDofGlob{node} 做 DOF 装配
    %
    % 当前接口：
    %   [R, K] = core.AssemblerField.computeResidualHessian(...)
    %   [R, K, K_internal, K_contact, M_inertial, R_internal] = ...
    %       core.AssemblerField.computeResidualHessianSplit(...)
    %
    % 说明：
    %   - 不再使用 core.State / core.Params / core.Material
    %   - 使用 assembled.dofState 作为唯一自由度容器
    %   - 材料信息由 elem.material 提供（如 RodInternalForceField 中那样）

    methods (Static)

        function [R, K] = computeResidualHessian(scene, assembled, dofMan, mode_dexp)
            if nargin < 4 || isempty(mode_dexp)
                mode_dexp = 'ad4';
            end

            % -------- 基本数据提取 --------
            elements  = assembled.elements;   % 全局 element 列表（1..Etot）
            topo      = assembled.topo;       % core.Topology，全局拓扑
            dofState  = assembled.dofState;   % 全局 DOFState

            maps = assembled.maps;
            if ~isfield(maps, 'elemOffset')
                error('AssemblerField: assembled.maps.elemOffset 缺失。');
            end
            if ~isfield(maps, 'nodeOffset')
                error('AssemblerField: assembled.maps.nodeOffset 缺失。');
            end
            elemOffset = maps.elemOffset;     % 1 x nObj，每个物体的单元全局偏移
            nodeOffset = maps.nodeOffset;     % 1 x nObj，每个物体的节点全局偏移

            % 全局自由 DOF 数
            nTot = dofMan.getTotalDofs();
            R    = zeros(nTot, 1);
            K    = zeros(nTot, nTot);

            % -------- 遍历 Scene 中的所有物体 / field --------
            nObj = numel(scene.objects);
            for oi = 1:nObj
                so   = scene.objects{oi};

                if isprop(so,'enableDOF') && ~so.enableDOF
                    continue;   % 纯几何物体，不参与力学装配
                end

                eOff = elemOffset(oi);    % 本物体在全局单元序号中的偏移
                nOff = nodeOffset(oi);    % 本物体在全局节点序号中的偏移

                fs = so.fields;
                if isempty(fs)
                    continue;
                end

                for fi = 1:numel(fs)
                    fld = fs{fi};

                    % ==================================================
                    % 1) element-based 场：有 elemIds 的 field
                    % ==================================================
                    if isprop(fld, 'elemIds') && ~isempty(fld.elemIds)
                        if ~ismethod(fld, 'computeElementContribution')
                            error(['AssemblerField: field "%s" 声称有 elemIds，', ...
                                '但未实现 computeElementContribution。'], class(fld));
                        end

                        elemIdsLocal = fld.elemIds;

                        for k = 1:numel(elemIdsLocal)
                            eL = elemIdsLocal(k);    % 本物体内部局部单元编号（1..Ne_i）
                            eG = eOff + eL;          % 对应的全局单元编号

                            if eG < 1 || eG > numel(elements)
                                error('AssemblerField: 全局单元索引 eG=%d 越界（1..%d）。', ...
                                    eG, numel(elements));
                            end

                            elem = elements{eG};

                            % 调用 field 的 computeElementContribution
                            [Re_full, Ke_full] = fld.computeElementContribution( ...
                                elem, topo, dofState, mode_dexp);

                            % --- DOF 装配（复用 DOFManager 的映射逻辑） ---
                            map = dofMan.getElementDofMap(elem);
                            loc = map.local;
                            glo = map.global;

                            if isempty(loc)
                                continue;
                            end

                            Re = Re_full(loc);
                            Ke = Ke_full(loc, loc);

                            R(glo)      = R(glo) + Re;
                            K(glo, glo) = K(glo, glo) + Ke;
                        end
                    end

                    % ==================================================
                    % 2) node-based 场：有 nodeIds 的 field（外力等）
                    % ==================================================
                    if isprop(fld, 'nodeIds') && ~isempty(fld.nodeIds)
                        if ~ismethod(fld, 'computeNodeContribution')
                            error(['AssemblerField: field "%s" 声称有 nodeIds，', ...
                                '但未实现 computeNodeContribution。'], class(fld));
                        end

                        nodeIdsLocal = fld.nodeIds;

                        for k = 1:numel(nodeIdsLocal)
                            nL = nodeIdsLocal(k);     % 物体内局部节点编号（1..Nn_i）
                            nG = nOff + nL;           % 全局节点编号

                            % 让 field 基于 DOFState + globalNodeId 计算该节点的局部 R,K
                            [Rloc, Kloc] = fld.computeNodeContribution(nL, dofState, nG);

                            % ==== 用 DOFManager.nodeDofGlob 做 DOF 映射 ====
                            glob = dofMan.nodeDofGlob{nG};   % dim_node x 1，全局 DOF 编号，0 表示被固定
                            if isempty(glob)
                                continue;
                            end

                            mask = (glob ~= 0);              % 只装配自由 DOF
                            gloNode = glob(mask);            % 该节点的自由 DOF 全局索引

                            if isempty(gloNode)
                                continue;
                            end

                            % 注意：Rloc / Kloc 是按“该节点局部 DOF 顺序”给出的
                            R_node_free = Rloc(mask);
                            K_node_free = Kloc(mask, mask);

                            R(gloNode)          = R(gloNode) + R_node_free;
                            K(gloNode, gloNode) = K(gloNode, gloNode) + K_node_free;
                        end
                    end

                end
            end
        end

        function [R, K, K_internal, K_contact, M_inertial, R_internal] = ...
                computeResidualHessianSplit(scene, assembled, dofMan, mode_dexp)

            if nargin < 4 || isempty(mode_dexp)
                mode_dexp = 'ad4';
            end

            % -------- 基本数据提取 --------
            elements  = assembled.elements;   % 全局 element 列表（1..Etot）
            topo      = assembled.topo;       % core.Topology，全局拓扑
            dofState  = assembled.dofState;   % 全局 DOFState

            maps = assembled.maps;
            if ~isfield(maps, 'elemOffset')
                error('AssemblerField: assembled.maps.elemOffset 缺失。');
            end
            if ~isfield(maps, 'nodeOffset')
                error('AssemblerField: assembled.maps.nodeOffset 缺失。');
            end
            elemOffset = maps.elemOffset;     % 1 x nObj，每个物体的单元全局偏移
            nodeOffset = maps.nodeOffset;     % 1 x nObj，每个物体的节点全局偏移

            % 全局自由 DOF 数（只统计 free DOF）
            nTot = dofMan.getTotalDofs();
            R          = zeros(nTot, 1);
            K          = zeros(nTot, nTot);
            K_internal = zeros(nTot, nTot);
            K_contact  = zeros(nTot, nTot);
            M_inertial = zeros(nTot, nTot);
            R_internal = zeros(nTot, 1);      % ★ 新增：只统计“结构内力”（element-based）的残差

            % -------- 遍历 Scene 中的所有物体 / field --------
            nObj = numel(scene.objects);
            for oi = 1:nObj
                so   = scene.objects{oi};

                if isprop(so, 'enableDOF') && ~so.enableDOF
                    continue;
                end

                eOff = elemOffset(oi);
                nOff = nodeOffset(oi);

                fs = so.fields;
                if isempty(fs)
                    continue;
                end

                for fi = 1:numel(fs)
                    fld = fs{fi};

                    % ==================================================
                    % 1) element-based 场：有 elemIds 的 field
                    %    - 一律视为“结构内力场”（internal）
                    %    - Re → 进入 R 和 R_internal
                    % ==================================================
                    if isprop(fld, 'elemIds') && ~isempty(fld.elemIds)
                        if ~ismethod(fld, 'computeElementContribution')
                            error(['AssemblerField: field "%s" 声称有 elemIds，', ...
                                '但未实现 computeElementContribution。'], class(fld));
                        end

                        elemIdsLocal = fld.elemIds;
                        for k = 1:numel(elemIdsLocal)
                            eL = elemIdsLocal(k);    % 本物体内部局部单元编号（1..Ne_i）
                            eG = eOff + eL;          % 对应的全局单元编号

                            if eG < 1 || eG > numel(elements)
                                error('AssemblerField: 全局单元索引 eG=%d 越界（1..%d）。', ...
                                    eG, numel(elements));
                            end

                            elem = elements{eG};

                            [Re_full, Ke_full] = fld.computeElementContribution( ...
                                elem, topo, dofState, mode_dexp);

                            map = dofMan.getElementDofMap(elem);
                            loc = map.local;
                            glo = map.global;

                            if isempty(loc)
                                continue;
                            end

                            Re = Re_full(loc);
                            Ke = Ke_full(loc, loc);

                            % 全局总残差 / 刚度
                            R(glo)      = R(glo)      + Re;
                            K(glo, glo) = K(glo, glo) + Ke;

                            % 结构刚度 + 结构残差（用于“冻结弹性残差”）
                            K_internal(glo, glo) = K_internal(glo, glo) + Ke;
                            R_internal(glo)      = R_internal(glo)      + Re;   % ★ 新增
                        end
                    end

                    % ==================================================
                    % 2) node-based 场：有 nodeIds 的 field
                    %    - ContactPenaltyField → K_contact
                    %    - NodeInertialForceField → M_inertial
                    %    - 其它有刚度的 → K_internal
                    % ==================================================
                    if isprop(fld, 'nodeIds') && ~isempty(fld.nodeIds)
                        if ~ismethod(fld, 'computeNodeContribution')
                            error(['AssemblerField: field "%s" 声称有 nodeIds，', ...
                                '但未实现 computeNodeContribution。'], class(fld));
                        end

                        nodeIdsLocal = fld.nodeIds;
                        for k = 1:numel(nodeIdsLocal)
                            nL = nodeIdsLocal(k);     % 物体内局部节点编号（1..Nn_i）
                            nG = nOff + nL;           % 全局节点编号

                            % 让 field 基于 DOFState + globalNodeId 计算该节点的局部 R,K
                            [Rloc, Kloc] = fld.computeNodeContribution(nL, dofState, nG);

                            % ==== 用 DOFManager.nodeDofGlob 做 DOF 映射 ====
                            glob = dofMan.nodeDofGlob{nG};   % dim_node x 1，全局 DOF 编号，0 表示被固定
                            if isempty(glob)
                                continue;
                            end

                            mask = glob > 0;                 % true 表示是自由 DOF
                            gloNode = glob(mask);
                            if isempty(gloNode)
                                continue;
                            end

                            % 注意：Rloc / Kloc 是按“该节点局部 DOF 顺序”给出的
                            R_node_free = Rloc(mask);
                            K_node_free = Kloc(mask, mask);

                            % 总残差 / 刚度
                            R(gloNode)          = R(gloNode)          + R_node_free;
                            K(gloNode, gloNode) = K(gloNode, gloNode) + K_node_free;

                            % ---------- 分类累加 ----------
                            if isa(fld, 'field.ContactPenaltyField')
                                % 接触刚度单独统计
                                K_contact(gloNode, gloNode) = ...
                                    K_contact(gloNode, gloNode) + K_node_free;

                            elseif isa(fld, 'field.NodeInertialForceField')
                                % 惯性场：Kloc 已经进 K_total。
                                % 额外通过 computeNodeMassMatrixContribution 装配质量矩阵。
                                if ismethod(fld, 'computeNodeMassMatrixContribution')
                                    Mloc = fld.computeNodeMassMatrixContribution(nL, dofState, nG);
                                    if ~isempty(Mloc)
                                        Mloc_free = Mloc(mask, mask);
                                        M_inertial(gloNode, gloNode) = ...
                                            M_inertial(gloNode, gloNode) + Mloc_free;
                                    end
                                end

                            else
                                % 其它 node-based 场（如重力、外力）：
                                % 若有刚度贡献，则视为“结构刚度”的一部分。
                                K_internal(gloNode, gloNode) = ...
                                    K_internal(gloNode, gloNode) + K_node_free;
                                % 注意：这些 node-based 内力（重力、外力等）
                                % 不计入 R_internal，仅保持 element-based 的“结构内力”在 R_internal 中。
                            end
                        end
                    end
                end
            end
        end
    end

end
