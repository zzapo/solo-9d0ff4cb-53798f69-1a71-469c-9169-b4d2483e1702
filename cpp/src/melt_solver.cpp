#include "melt/melt_solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace melt {

namespace {

// 由比焓求温度：h<=0 冰（T<=0），0<h<L 糊状（T=0），h>=L 水
inline double temperatureOfEnthalpy(double h, double c, double L) {
    if (h <= 0.0) return h / c;
    if (h < L)    return 0.0;
    return (h - L) / c;
}

// 液相分数
inline double liquidFraction(double h, double L) {
    if (h <= 0.0) return 0.0;
    if (h >= L)   return 1.0;
    return h / L;
}

} // namespace

std::string validate(const CaseInput& in) {
    if (!(in.T1 > 0.0))        return "初始板温 T1 必须高于 0 ℃";
    if (!(in.T2 > 0.0))        return "降温后板温 T2 必须高于 0 ℃";
    if (in.tCool < 0.0)        return "降温时刻不能为负";
    if (in.targetLo < 0.0 || in.targetHi < in.targetLo)
        return "目标融深区间无效";
    if (in.timerFirst <= 0.0 || in.timerStep <= 0.0 || in.timerCount <= 0)
        return "定时器档位设置无效";
    if (!(in.dx > 0.0))        return "空间分辨率必须为正";
    if (!(in.endTime > 0.0))   return "模拟结束时刻必须为正";
    if (!(in.domainLen > 0.0)) return "计算域长度必须为正";
    if (!(in.foNumber > 0.0 && in.foNumber < 0.5))
        return "显式傅里叶数须位于 (0, 0.5)";
    if (!(in.mat.alpha > 0.0 && in.mat.c > 0.0 && in.mat.L > 0.0))
        return "物性参数必须为正";
    double lastCutoff = in.timerFirst + in.timerStep * (in.timerCount - 1);
    if (lastCutoff > in.endTime)
        return "最晚断电时刻超过模拟结束时刻";
    return "";
}

CutoffResult simulateCutoff(const CaseInput& in, double cutoffTime) {
    const double alpha = in.mat.alpha;
    const double c     = in.mat.c;
    const double L     = in.mat.L;
    const double dx    = in.dx;
    const double r     = in.foNumber;
    const double dt    = r * dx * dx / alpha;

    const long steps = std::lround(std::ceil(in.endTime / dt));
    const int  N     = static_cast<int>(std::ceil(in.domainLen / dx)) + 2;
    const double gridEnd = (N - 1) * dx; // 最末格中心坐标 mm

    std::vector<double> h(N, 0.0);  // 比焓场，初值 0（冰，0 ℃）
    std::vector<double> T(N, 0.0);
    std::vector<double> hNew(N, 0.0);

    // 冰水界面首次推进到远端截断边界的时刻（最末格焓离开初始值 0）
    double farArrival = -1.0;

    for (long n = 0; n < steps; ++n) {
        const double t = n * dt;
        for (int i = 0; i < N; ++i)
            T[i] = temperatureOfEnthalpy(h[i], c, L);

        hNew = h;

        // 壁面节点 0：虚节点法
        if (t < cutoffTime) {
            // 定温壁面（分段板温），ghost = 2*Tw - T0
            const double Tw = (t < in.tCool) ? in.T1 : in.T2;
            const double ghost = 2.0 * Tw - T[0];
            hNew[0] += r * c * (T[1] - 2.0 * T[0] + ghost);
        } else {
            // 断电绝热，ghost = T0（零梯度）
            hNew[0] += r * c * (T[1] - T[0]);
        }

        // 内部节点显式扩散
        for (int i = 1; i < N - 1; ++i)
            hNew[i] += r * c * (T[i - 1] - 2.0 * T[i] + T[i + 1]);

        // 远端绝热（半无限域的截断边界；正常工况热扰动到不了这里）
        hNew[N - 1] += r * c * (T[N - 2] - T[N - 1]);

        h.swap(hNew);

        if (farArrival < 0.0 && h[N - 1] > 0.0)
            farArrival = (n + 1) * dt;
    }

    // 能量当量融深：单位面积总焓 / L（等密度假设）
    double totalEnthalpy = 0.0;
    for (double v : h) totalEnthalpy += v;
    const double energyDepth = totalEnthalpy * dx / L;

    // 液相分数线性插值的瞬时界面（参考量）
    double front = 0.0;
    bool transitionFound = false;
    for (int i = 0; i < N - 1; ++i) {
        const double fl = liquidFraction(h[i], L);
        const double fr = liquidFraction(h[i + 1], L);
        if (fl > 0.0 && fr < 1.0) {
            const double den = fl - fr;
            double frac = den == 0.0 ? 0.0 : (1.0 - fl) / den;
            frac = std::min(1.0, std::max(0.0, frac));
            front = (i + frac) * dx;
            transitionFound = true;
            break;
        }
    }
    // 末格已被扰动但全程找不到液相/糊状过渡，说明界面已推进到远端
    // （细网格下末格已完全熔化时旧实现会误报 0 mm）；按网格末端截断显示
    if (!transitionFound && h[N - 1] > 0.0)
        front = gridEnd;

    CutoffResult out;
    out.cutoffTime = cutoffTime;
    out.finalDepth = energyDepth;
    out.frontAtEnd = front;
    out.farEndArrivalTime = farArrival;
    if (farArrival >= 0.0) {
        // 界面已到远端：结束界面读数必然失真，须放大域长复算
        out.frontRecompute = true;
        // 通电期间（壁面仍在定温注热）到达远端：绝热截断改变了壁面热流，
        // 能量当量融深同样失真，两项读数均需复算
        if (farArrival <= cutoffTime + 1e-12)
            out.depthRecompute = true;
    }
    return out;
}

SweepResult runSweep(const CaseInput& in, bool markQualified) {
    SweepResult res;
    const std::string err = validate(in);
    if (!err.empty()) {
        res.warnings.push_back(err);
        return res;
    }

    res.dx = in.dx;
    res.timeStep = in.foNumber * in.dx * in.dx / in.mat.alpha;
    res.stepsPerCase = std::lround(std::ceil(in.endTime / res.timeStep));
    res.cellCount = static_cast<int>(std::ceil(in.domainLen / in.dx)) + 2;
    res.rows.reserve(in.timerCount);

    for (int k = 0; k < in.timerCount; ++k) {
        const double cutoff = in.timerFirst + in.timerStep * k;
        CutoffResult row = simulateCutoff(in, cutoff);
        if (markQualified)
            // 通电期间界面已到达远端的档位，融深读数失真，退出合格名单；
            // 断电后才到达远端的档位，仅结束界面待复算，最终融深照常参与判档
            row.qualified = !row.depthRecompute &&
                            (row.finalDepth >= in.targetLo &&
                             row.finalDepth <= in.targetHi);
        res.rows.push_back(row);
    }

    // 域长诊断：按受影响档位与需复算读数逐项给出告警
    auto fmtTime = [](double t) {
        char buf[48];
        std::snprintf(buf, sizeof(buf), "%g", t);
        return std::string(buf);
    };
    for (const auto& row : res.rows) {
        if (row.depthRecompute) {
            res.warnings.push_back(
                fmtTime(row.cutoffTime) + " s 档：冰水界面在通电期间（约 " +
                fmtTime(row.farEndArrivalTime) +
                " s）已到达计算域远端，结束界面与最终融深均需放大 domainLen 复算，"
                "该档退出合格名单");
        } else if (row.frontRecompute) {
            res.warnings.push_back(
                fmtTime(row.cutoffTime) + " s 档：冰水界面在断电后（约 " +
                fmtTime(row.farEndArrivalTime) +
                " s）到达计算域远端，结束界面读数需放大 domainLen 复算，"
                "最终融深仍可用于合格判定");
        }
    }

    return res;
}

} // namespace melt
