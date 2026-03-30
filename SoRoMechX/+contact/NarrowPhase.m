classdef NarrowPhase
    % CONTACT.NARROWPHASE
    %
    % 收集所有窄相几何算法：
    %   - segment-segment 最近距离
    %   - capsule-capsule  (rod–rod)
    %   - capsule-triangle (rod–surface)
    %
    % 以及一个 evaluatePair(primA, primB) 的统一本地分发接口。

    properties (Constant, Access = private)
        % 数值常数
        EPS_SMALL   = 1e-12;
        EPS_SEG     = 1e-15;
        EPS_BARY    = 1e-8;
        EPS_VERTEX  = 1e-6;

        % 方向过滤：法向与杆轴向夹角阈值（85°）
        COS_THETA_MAX = cosd(5);
    end

    methods (Static)

        function result = evaluatePair(primA, primB)
            % 默认空结果
            result = struct( ...
                'valid',      false, ...
                'hasContact', false, ...
                'gap',        NaN, ...
                'distance',   NaN, ...
                'normal',     [], ...
                'pointA',     [], ...
                'pointB',     [], ...
                'geomType',   '', ...
                'featureA',   struct(), ...
                'featureB',   struct() );

            import contact.PrimitiveType;

            tA = primA.type;
            tB = primB.type;

            if tA == PrimitiveType.Capsule && tB == PrimitiveType.Capsule
                result = contact.NarrowPhase.capsuleCapsule(primA, primB);

            elseif (tA == PrimitiveType.Capsule && tB == PrimitiveType.Triangle) || ...
                   (tA == PrimitiveType.Triangle && tB == PrimitiveType.Capsule)
                result = contact.NarrowPhase.capsuleTriangle(primA, primB);

            else
                result.valid = false;
            end
        end

        %------------------------------------------------------------------
        % 胶囊–胶囊（rod–rod）
        %------------------------------------------------------------------
        function res = capsuleCapsule(primA, primB)
            % 默认输出：无效
            res = struct( ...
                'valid',    false, ...
                'hasContact', false, ...
                'gap',      inf, ...
                'distance', NaN, ...
                'pointA',   [], ...
                'pointB',   [], ...
                'normal',   [], ...
                'geomType', 'line-line', ...
                'featureA', struct(), ...
                'featureB', struct());

            import contact.PrimitiveType;

            if primA.type ~= PrimitiveType.Capsule || primB.type ~= PrimitiveType.Capsule
                return;
            end

            % --- 1) 取出线段端点与半径 ---
            p0A = primA.p0(:);
            p1A = primA.p1(:);
            rA  = primA.radius;

            p0B = primB.p0(:);
            p1B = primB.p1(:);
            rB  = primB.radius;

            % --- 2) 线段方向（杆轴向） ---
            vA = p1A - p0A;
            vB = p1B - p0B;

            nA = norm(vA);
            nB = norm(vB);

            if nA > 0
                tA = vA / nA;
            else
                tA = [1;0;0];
            end
            if nB > 0
                tB = vB / nB;
            else
                tB = [0;1;0];
            end

            % --- 3) 线段–线段最近点 ---
            [d, P, Q, sA, sB] = contact.NarrowPhase.segmentSegmentDistance( ...
                p0A, p1A, p0B, p1B);

            % clamp 到 [0,1]
            sA = max(0, min(1, sA));
            sB = max(0, min(1, sB));

            % --- 4) 中心线间距 & gap ---
            Rtot = rA + rB;
            gap  = d - Rtot;

            % --- 5) 法向 n（从 A 指向 B） ---
            eps_d = contact.NarrowPhase.EPS_SMALL;
            if d > eps_d
                n = (Q - P) / d;
            else
                c  = cross(tA, tB);
                nc = norm(c);
                if nc > 1e-6
                    n = c / nc;
                else
                    tmp = [1;0;0];
                    if abs(dot(tmp, tA)) > 0.9
                        tmp = [0;1;0];
                    end
                    n = tmp - dot(tmp, tA) * tA;
                    n = n / max(norm(n), eps_d);
                end
            end

            % --- 6) sA, sB 区域分类 ---
            eps_s = 1e-6;
            if sA <= eps_s
                locA = 'end0';
            elseif sA >= 1 - eps_s
                locA = 'end1';
            else
                locA = 'interior';
            end

            if sB <= eps_s
                locB = 'end0';
            elseif sB >= 1 - eps_s
                locB = 'end1';
            else
                locB = 'interior';
            end

            % --- 7) 法向过滤（修正版本） ---
            % 默认：对 rod 内部（包括“单元端点但不是整根 rod 真实端点”）仍要求法向近垂直杆轴。
            % 仅当接触点落在端部且该端确实是“整根 rod 的真实端点”时，才对该侧放宽过滤。
            cosThetaMax = contact.NarrowPhase.COS_THETA_MAX;
            na = abs(dot(n, tA));
            nb = abs(dot(n, tB));

            % 接触点是否落在该 primitive 的端部
            isEndA0 = (sA <= eps_s);
            isEndA1 = (sA >= 1 - eps_s);
            isEndB0 = (sB <= eps_s);
            isEndB1 = (sB >= 1 - eps_s);

            % 是否整根 rod 的真实端点（若 tag 缺失，默认 false，行为更保守）
            physEndA = false;
            physEndB = false;

            if isstruct(primA.tag) && isfield(primA.tag, 'isRodEnd0') ...
                    && isfield(primA.tag, 'isRodEnd1')
                physEndA = (isEndA0 && logical(primA.tag.isRodEnd0)) || ...
                           (isEndA1 && logical(primA.tag.isRodEnd1));
            end

            if isstruct(primB.tag) && isfield(primB.tag, 'isRodEnd0') ...
                    && isfield(primB.tag, 'isRodEnd1')
                physEndB = (isEndB0 && logical(primB.tag.isRodEnd0)) || ...
                           (isEndB1 && logical(primB.tag.isRodEnd1));
            end

            % 对“非真实端点”侧仍必须垂直过滤
            if ~physEndA && (na > cosThetaMax)
                return;
            end
            if ~physEndB && (nb > cosThetaMax)
                return;
            end

            % --- 8) 胶囊表面接触点 ---
            pointA = P + rA * n;
            pointB = Q - rB * n;

            % --- 9) 填充结果 ---
            res.valid      = true;
            res.hasContact = (gap <= 0);
            res.gap        = gap;
            res.distance   = d;
            res.pointA     = pointA;
            res.pointB     = pointB;
            res.normal     = n;

            fA = struct();
            fA.elemId   = primA.tag.elemId;
            fA.s        = sA;
            fA.location = locA;

            fB = struct();
            fB.elemId   = primB.tag.elemId;
            fB.s        = sB;
            fB.location = locB;

            res.featureA = fA;
            res.featureB = fB;
        end

        %------------------------------------------------------------------
        % 胶囊–三角面（rod–surface）
        %------------------------------------------------------------------
        function res = capsuleTriangle(primA, primB)
            % （此处保持你原代码不变）
            import contact.PrimitiveType;

            swapped = false;
            if primA.type == PrimitiveType.Triangle && primB.type == PrimitiveType.Capsule
                tmp   = primA;
                primA = primB;
                primB = tmp;
                swapped = true;
            end

            res = struct( ...
                'valid',      false, ...
                'hasContact', false, ...
                'gap',        NaN, ...
                'distance',   NaN, ...
                'normal',     [], ...
                'pointA',     [], ...
                'pointB',     [], ...
                'geomType',   'line-triangle', ...
                'featureA',   struct(), ...
                'featureB',   struct());

            if primA.type ~= PrimitiveType.Capsule || primB.type ~= PrimitiveType.Triangle
                return;
            end

            p0 = primA.p0(:);
            p1 = primA.p1(:);
            r  = primA.radius;

            v0 = primB.v0(:);
            v1 = primB.v1(:);
            v2 = primB.v2(:);

            [distSegTri, Pseg, Ptri, sSeg, bary, caseType, edgeId] = ...
                contact.NarrowPhase.segmentTriangleDistance(p0, p1, v0, v1, v2);

            if ~isfinite(distSegTri)
                return;
            end

            dirRod = p1 - p0;
            nDir   = norm(dirRod);
            if nDir > 0
                tRod = dirRod / nDir;
            else
                tRod = [1;0;0];
            end

            e1      = v1 - v0;
            e2      = v2 - v0;
            n_raw   = cross(e1, e2);
            nrmN    = norm(n_raw);
            if nrmN > 0
                nTri = n_raw / nrmN;
            else
                nTri = [0;0;1];
            end

            eps_d = contact.NarrowPhase.EPS_SMALL;
            if distSegTri > eps_d
                n = (Ptri - Pseg) / distSegTri;
            else
                n = nTri;
            end

            if strcmp(caseType, 'edge') || strcmp(caseType, 'vertex')
                cosThetaMax = contact.NarrowPhase.COS_THETA_MAX;
                na = abs(dot(n, tRod));
                if na > cosThetaMax
                    return;
                end

                if edgeId ~= 0
                    if     edgeId == 1
                        q0 = v0; q1 = v1;
                    elseif edgeId == 2
                        q0 = v1; q1 = v2;
                    else
                        q0 = v2; q1 = v0;
                    end
                    tEdgeVec = q1 - q0;
                    nEdge    = norm(tEdgeVec);
                    if nEdge > 0
                        tEdge = tEdgeVec / nEdge;
                        nb = abs(dot(n, tEdge));
                        if nb > cosThetaMax
                            return;
                        end
                    end
                end
            end

            gap = distSegTri - r;

            pointCaps = Pseg + n * r;
            pointTri  = Ptri;

            if ~swapped
                pointA = pointCaps;
                pointB = pointTri;
                normal = n;
                featA_isCaps = true;
            else
                pointA = pointTri;
                pointB = pointCaps;
                normal = -n;
                featA_isCaps = false;
            end

            featCaps = struct();
            if isfield(primA.tag, 'elemId')
                featCaps.elemId = primA.tag.elemId;
            else
                featCaps.elemId = primA.localId;
            end
            featCaps.s = sSeg;
            if sSeg < 1e-3
                featCaps.location = 'endA';
            elseif sSeg > 1 - 1e-3
                featCaps.location = 'endB';
            else
                featCaps.location = 'side';
            end

            featTri = struct();
            featTri.faceId = primB.localId;
            if isfield(primB.tag, 'nodeIds')
                featTri.nodeIds = primB.tag.nodeIds;
            end
            featTri.bary   = bary;
            featTri.edgeId = edgeId;

            if featA_isCaps
                featA = featCaps;
                featB = featTri;
            else
                featA = featTri;
                featB = featCaps;
            end

            res.valid      = true;
            res.hasContact = (gap <= 0);
            res.gap        = gap;
            res.distance   = distSegTri;
            res.normal     = normal;
            res.pointA     = pointA;
            res.pointB     = pointB;
            res.featureA   = featA;
            res.featureB   = featB;
        end

    end

    %======================================================================
    % 几何工具函数（私有）——保持你原实现不变
    %======================================================================
    methods (Static, Access = private)

        function [dist, P, Q, sBest, tBest] = segmentSegmentDistance(p0, p1, q0, q1)
            SMALL = contact.NarrowPhase.EPS_SEG;

            p0 = p0(:); p1 = p1(:);
            q0 = q0(:); q1 = q1(:);

            u = p1 - p0;
            v = q1 - q0;
            w0 = p0 - q0;

            a = dot(u,u);
            c = dot(v,v);

            if a < SMALL && c < SMALL
                P = p0; Q = q0;
                diff = P - Q;
                dist = norm(diff);
                sBest = 0; tBest = 0;
                return;
            elseif a < SMALL
                [dist, Q, tBest] = contact.NarrowPhase.pointSegmentDistance(p0, q0, q1);
                P = p0; sBest = 0;
                return;
            elseif c < SMALL
                [dist, P, sBest] = contact.NarrowPhase.pointSegmentDistance(q0, p0, p1);
                Q = q0; tBest = 0;
                return;
            end

            b  = dot(u,v);
            d0 = dot(u,w0);
            e  = dot(v,w0);
            D  = a*c - b*b;

            dist2Best = Inf;
            Pbest = [0;0;0];
            Qbest = [0;0;0];
            sBest = 0;
            tBest = 0;

            if D > SMALL
                sLine = (b*e - c*d0) / D;
                tLine = (a*e - b*d0) / D;

                if sLine >= 0 && sLine <= 1 && tLine >= 0 && tLine <= 1
                    P1 = p0 + sLine * u;
                    Q1 = q0 + tLine * v;
                    diff = P1 - Q1;
                    d2   = dot(diff,diff);
                    if d2 < dist2Best
                        dist2Best = d2;
                        Pbest = P1; Qbest = Q1;
                        sBest = sLine; tBest = tLine;
                    end
                end
            end

            tP0 = - dot(v, q0 - p0) / c;
            tP0 = max(0, min(1, tP0));
            P2 = p0;
            Q2 = q0 + tP0 * v;
            diff = P2 - Q2;
            d2   = dot(diff,diff);
            if d2 < dist2Best
                dist2Best = d2;
                Pbest = P2; Qbest = Q2;
                sBest = 0; tBest = tP0;
            end

            tP1 = - dot(v, q0 - p1) / c;
            tP1 = max(0, min(1, tP1));
            P3 = p1;
            Q3 = q0 + tP1 * v;
            diff = P3 - Q3;
            d2   = dot(diff,diff);
            if d2 < dist2Best
                dist2Best = d2;
                Pbest = P3; Qbest = Q3;
                sBest = 1; tBest = tP1;
            end

            sQ0 = - dot(u, p0 - q0) / a;
            sQ0 = max(0, min(1, sQ0));
            Q4 = q0;
            P4 = p0 + sQ0 * u;
            diff = P4 - Q4;
            d2   = dot(diff,diff);
            if d2 < dist2Best
                dist2Best = d2;
                Pbest = P4; Qbest = Q4;
                sBest = sQ0; tBest = 0;
            end

            sQ1 = - dot(u, p0 - q1) / a;
            sQ1 = max(0, min(1, sQ1));
            Q5 = q1;
            P5 = p0 + sQ1 * u;
            diff = P5 - Q5;
            d2   = dot(diff,diff);
            if d2 < dist2Best
                dist2Best = d2;
                Pbest = P5; Qbest = Q5;
                sBest = sQ1; tBest = 1;
            end

            dist = sqrt(max(dist2Best, 0));
            P    = Pbest;
            Q    = Qbest;
        end

        function [dist, Qproj, tBest] = pointSegmentDistance(P, q0, q1)
            P  = P(:);
            q0 = q0(:);
            q1 = q1(:);

            v = q1 - q0;
            c = dot(v,v);
            SMALL = contact.NarrowPhase.EPS_SEG;

            if c < SMALL
                Qproj = q0;
                dist  = norm(P - Qproj);
                tBest = 0;
                return;
            end

            t = - dot(v, q0 - P) / c;
            t = max(0, min(1, t));

            Qproj = q0 + t * v;
            dist  = norm(P - Qproj);
            tBest = t;
        end

        function [dist, Pseg, Ptri, sBest, baryBest, caseType, edgeId] = ...
                segmentTriangleDistance(p0, p1, v0, v1, v2)
            SMALL = contact.NarrowPhase.EPS_SMALL;

            p0 = p0(:); p1 = p1(:);
            v0 = v0(:); v1 = v1(:); v2 = v2(:);

            d  = p1 - p0;
            e0 = v1 - v0;
            e1 = v2 - v0;
            n_raw = cross(e0, e1);
            n2    = dot(n_raw, n_raw);

            dist     = Inf;
            Pseg     = [0;0;0];
            Ptri     = [0;0;0];
            sBest    = 0;
            baryBest = [1;0;0];
            caseType = 'degenerate';
            edgeId   = 0;

            if n2 < SMALL
                return;
            end

            nTri = n_raw / sqrt(n2);

            denom = dot(nTri, d);
            if abs(denom) > SMALL
                tStar = dot(nTri, (v0 - p0)) / denom;
            else
                tStar = 0.5;
            end

            sSeg  = min(max(tStar, 0), 1);
            Pseg0 = p0 + sSeg * d;

            distSigned = dot(nTri, (Pseg0 - v0));
            Pplane     = Pseg0 - distSigned * nTri;
            distPlane  = abs(distSigned);

            bary = contact.NarrowPhase.computeBarycentricCoords(Pplane, v0, v1, v2);

            b0 = bary(1); b1 = bary(2); b2 = bary(3);
            epsB = contact.NarrowPhase.EPS_BARY;

            inside = (b0 >= -epsB) && (b1 >= -epsB) && (b2 >= -epsB) && ...
                     (b0 <= 1+epsB) && (b1 <= 1+epsB) && (b2 <= 1+epsB);

            if inside
                dist     = distPlane;
                Pseg     = Pseg0;
                Ptri     = Pplane;
                sBest    = sSeg;
                baryBest = bary;
                caseType = 'face';
                edgeId   = 0;
                return;
            end

            edges = { ...
                {v0, v1}, ...
                {v1, v2}, ...
                {v2, v0} };

            distBest = Inf;
            Pbest    = Pseg;
            Qbest    = Ptri;
            sBestLoc = 0;
            edgeIdLoc= 0;
            tEdgeLoc = 0;

            for ei = 1:3
                q0 = edges{ei}{1};
                q1 = edges{ei}{2};

                [distEdge, P, Q, sEdge, tEdge] = ...
                    contact.NarrowPhase.segmentSegmentDistance(p0, p1, q0, q1);

                if distEdge < distBest
                    distBest = distEdge;
                    Pbest    = P;
                    Qbest    = Q;
                    sBestLoc = sEdge;
                    edgeIdLoc= ei;
                    tEdgeLoc = tEdge;
                end
            end

            dist   = distBest;
            Pseg   = Pbest;
            Ptri   = Qbest;
            sBest  = sBestLoc;
            edgeId = edgeIdLoc;

            switch edgeIdLoc
                case 1
                    b0 = 1 - tEdgeLoc; b1 = tEdgeLoc; b2 = 0;
                case 2
                    b0 = 0; b1 = 1 - tEdgeLoc; b2 = tEdgeLoc;
                case 3
                    b0 = tEdgeLoc; b1 = 0; b2 = 1 - tEdgeLoc;
                otherwise
                    b0 = 1; b1 = 0; b2 = 0;
            end
            baryLoc  = [b0; b1; b2];
            baryBest = baryLoc;

            epsV = contact.NarrowPhase.EPS_VERTEX;
            if sum(baryLoc > 1 - epsV) == 1
                caseType = 'vertex';
            else
                caseType = 'edge';
            end
        end

        function bary = computeBarycentricCoords(P, v0, v1, v2)
            P  = P(:);  v0 = v0(:); v1 = v1(:); v2 = v2(:);

            e0 = v1 - v0;
            e1 = v2 - v0;
            vP = P  - v0;

            d00 = dot(e0, e0);
            d01 = dot(e0, e1);
            d11 = dot(e1, e1);
            d20 = dot(vP, e0);
            d21 = dot(vP, e1);

            denom = d00 * d11 - d01 * d01;
            if abs(denom) < 1e-16
                bary = [1;0;0];
                return;
            end

            v = (d11*d20 - d01*d21) / denom;
            w = (d00*d21 - d01*d20) / denom;
            u = 1 - v - w;

            bary = [u; v; w];
        end

    end
end
