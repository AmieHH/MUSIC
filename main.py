import os
import sys
import csv
import time
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

def delay_music_all(
    data,
    df=120e3,             # 子载波间隔 Δf
    K=11,                 # 多径条数（11）
    mwin=None,            # 滑窗长度 (>K)，默认 N//2
    taumax=None,          # 扫描上限（秒），默认 min(1/df, 2e-6)
    coarse_step_ns=2.0,   # 粗扫步长（ns）
    fine_step_ns=0.25,    # 细化步长（ns）
    min_peak_sep_ns=5.0,  # 粗峰最小间隔（ns）
    fb_smoothing=True,    # 前后向平滑
    diag_loading=1e-3,    # 对角加载系数（相对 trace(R)/m）
    chunk_size=32,        # 分批尺寸，避免内存过大
    do_amplitude_ls=False,# 可选：回归各路径复幅度

    # ==== 新增的两个 CSV 路径 ====
    csv_path_toa="delay_music_results.csv",      # TOA 实时 CSV
    csv_path_tdoa="delay_music_tdoa.csv",        # TDOA 实时 CSV
    reset_csv=False       # 是否覆盖重建两份 CSV（True=删除旧表并重写表头）
):
    """
    data: 复数 ndarray, shape = (num, 1, symbol, att, N=480)
    返回: list[dict]，每个样本一个 dict:
      res['ok']: bool
      res['tau_hat']: (K,) TOA（秒，已解绕、升序）
      res['tdoa']:    (K,) TDOA（相对时延，减去最早 TOA）
      res['P']:       (G,) 粗扫伪谱
      res['tau_grid']:(G,) 粗扫网格（秒）
      （可选）res['alpha']: {(ant, sym): (K,)} 复幅度
    同时实时写入两份 CSV：
      1) csv_path_toa:  num_id, TOA1_ns ... TOA11_ns
      2) csv_path_tdoa: num_id, TDOA1_ns ... TDOA11_ns
    """
    t0_total = time.time()

    assert data.ndim == 5 and data.shape[1] == 1, "data 必须是 (num, 1, symbol, att, N)"
    num, _, S, A, N = data.shape

    # ---- 准备 CSV（TOA & TDOA）----
    toa_file, toa_writer = _prepare_csv(csv_path_toa, K, reset_csv, prefix="TOA")
    tdoa_file, tdoa_writer = _prepare_csv(csv_path_tdoa, K, reset_csv, prefix="TDOA")

    if mwin is None:
        mwin = max(K + 8, N // 2)  # 起步: N//2，并保证 >K
    if mwin <= K:
        toa_file.close(); tdoa_file.close()
        raise ValueError("mwin 必须 > K")

    if taumax is None:
        taumax = min(1.0/df, 2e-6)  # 室内常用 1~2 μs 即可

    # 网格与常量
    coarse_step = coarse_step_ns * 1e-9
    fine_step   = fine_step_ns   * 1e-9
    minsep_bins = max(1, int(round(min_peak_sep_ns / coarse_step_ns)))
    period = 1.0 / df

    tau_grid = np.arange(0.0, taumax, coarse_step)   # (G,)
    G = tau_grid.size

    n_vec = np.arange(mwin, dtype=np.float64)[:, None]       # (mwin,1)
    Agrid = np.exp(-1j * 2*np.pi * df * (n_vec @ tau_grid[None, :]))  # (mwin,G)
    I_m = np.eye(mwin)
    J = np.fliplr(I_m) if fb_smoothing else None

    results = [None] * num

    print(f"[START] num={num}, N={N}, S={S}, A={A}, K={K}, mwin={mwin}, "
          f"taumax={taumax*1e6:.3f} us, coarse={coarse_step_ns} ns, fine={fine_step_ns} ns, "
          f"fb_smoothing={fb_smoothing}, TOA csv='{csv_path_toa}', TDOA csv='{csv_path_tdoa}'")
    sys.stdout.flush()

    # 按 chunk 处理，节省内存
    for s0 in range(0, num, chunk_size):
        s1 = min(num, s0 + chunk_size)
        batch = data[s0:s1, 0]     # (b, S, A, N)
        b = batch.shape[0]
        t_chunk = time.time()
        print(f"\n[CHUNK] {s0}:{s1}  (b={b})  开始建快照 ...")
        sys.stdout.flush()

        # === 频域滑窗：得到 (b, S, A, Lseg, mwin)
        win = sliding_window_view(batch, window_shape=mwin, axis=-1)  # (b,S,A,Lseg,mwin)
        Lseg = win.shape[3]
        X = win.reshape(b, S*A*Lseg, mwin).astype(np.complex128, copy=False)  # (b, L, mwin)

        # 预处理：去均值 + 常相位对齐
        X = X - X.mean(axis=-1, keepdims=True)
        ph = np.angle(X.sum(axis=-1, keepdims=False))
        X *= np.exp(-1j * ph)[..., None]

        # 转置: (b, mwin, L)
        X = np.swapaxes(X, 1, 2)
        L = X.shape[2]
        print(f"[CHUNK] {s0}:{s1}  快照维度: (mwin={mwin}, L={L})，计算协方差 ...")
        sys.stdout.flush()

        # === 协方差：批量计算 (b, mwin, mwin)
        R = np.einsum('bml,bnl->bmn', X, X.conj(), optimize=True) / float(L)
        # 对角加载
        tr = np.trace(R, axis1=1, axis2=2).real
        R += (diag_loading * tr / mwin)[:, None, None] * I_m[None, :, :]

        # 前后向平滑
        if fb_smoothing:
            R = 0.5 * (R + J[None, :, :] @ R.conj() @ J[None, :, :])

        print(f"[CHUNK] {s0}:{s1}  EVD 分解 ...")
        sys.stdout.flush()

        # === 子空间分解（批量 eigh）
        evals, evecs = np.linalg.eigh(R)  # evals: (b,mwin), evecs: (b,mwin,mwin), 升序
        if mwin - K <= 0:
            for bi in range(b):
                results[s0 + bi] = dict(ok=False, reason="mwin-K <= 0")
                _csv_write_row(toa_writer, toa_file, s0 + bi, [], K)
                _csv_write_row(tdoa_writer, tdoa_file, s0 + bi, [], K)
            continue
        Qn = evecs[..., :mwin-K]  # (b, mwin, mwin-K)
        QnH = np.transpose(Qn.conj(), (0, 2, 1))  # (b, mwin-K, mwin)

        print(f"[CHUNK] {s0}:{s1}  计算 MUSIC 伪谱 (G={G}) ...")
        sys.stdout.flush()

        # === MUSIC 伪谱：批量计算 Den 与 P
        Hden = np.einsum('bqm,mg->bqg', QnH, Agrid, optimize=True) # (b, mwin-K, G)
        Den = (np.abs(Hden) ** 2).sum(axis=1) + 1e-18              # (b, G)
        P = 1.0 / Den                                              # (b, G)

        print(f"[CHUNK] {s0}:{s1}  开始逐样本择峰/细化/写CSV(TOA+TDOA) ...")
        sys.stdout.flush()

        # === 每个样本：择峰 + 细化 + 解绕 + TDOA + CSV ===
        for bi in range(b):
            global_idx = s0 + bi
            P_i = P[bi]
            cand = _pick_topk_localmax(P_i, K, minsep_bins)

            if cand.size < K:
                results[global_idx] = dict(ok=False,
                                           reason=f"peaks {cand.size} < K",
                                           P=P_i, tau_grid=tau_grid)
                _csv_write_row(toa_writer,  toa_file,  global_idx, [], K)
                _csv_write_row(tdoa_writer, tdoa_file, global_idx, [], K)
                print(f"[{global_idx+1}/{num}] Peaks不足: {cand.size} < {K}  -> CSV(TOA/TDOA)已写空行")
                sys.stdout.flush()
                continue

            tau_hat = []
            half_bins = 6  # 在 ±6 个粗格点范围细化
            for c in cand:
                l = max(0, c - half_bins)
                r = min(G - 1, c + half_bins)
                tL, tR = tau_grid[l], tau_grid[r]
                if tR - tL < fine_step:
                    tau_fine = np.array([tau_grid[c]])
                else:
                    nsteps = int(np.ceil((tR - tL) / fine_step)) + 1
                    tau_fine = np.linspace(tL, tR, nsteps)

                Af = np.exp(-1j * 2*np.pi * df * (n_vec @ tau_fine[None, :]))  # (mwin,F)
                Hf = QnH[bi] @ Af      # (mwin-K, F)
                Pf = 1.0 / ((np.abs(Hf) ** 2).sum(axis=0) + 1e-18)
                tau_hat.append(tau_fine[np.argmax(Pf)])

            tau_hat = np.array(sorted(tau_hat), dtype=np.float64)
            tau_hat = _unwrap_by_period_sorted(tau_hat, period)
            tdoa = tau_hat - tau_hat.min()

            # 保存结果到内存
            results[global_idx] = dict(ok=True, tau_hat=tau_hat, tdoa=tdoa, P=P_i, tau_grid=tau_grid)

            # 实时写 CSV（TOA/TDOA，单位 ns）
            toa_ns  = list(tau_hat * 1e9)      # 秒 -> 纳秒
            tdoa_ns = list(tdoa    * 1e9)
            _csv_write_row(toa_writer,  toa_file,  global_idx, toa_ns,  K)
            _csv_write_row(tdoa_writer, tdoa_file, global_idx, tdoa_ns, K)

            print(f"[{global_idx+1}/{num}] 完成  择峰={len(cand)}  CSV写入 -> "
                  f"TOA(ns)[min,max]=({toa_ns[0]:.3f},{toa_ns[-1]:.3f})  "
                  f"TDOA(ns)[min,max]=({tdoa_ns[0]:.3f},{tdoa_ns[-1]:.3f})")
            sys.stdout.flush()

        dt_chunk = time.time() - t_chunk
        print(f"[CHUNK] {s0}:{s1}  完成，用时 {dt_chunk:.2f}s")
        sys.stdout.flush()

    # 关闭 CSV
    toa_file.close()
    tdoa_file.close()

    dt_total = time.time() - t0_total
    print(f"\n[DONE] 全部完成。样本数={num}，总用时 {dt_total:.2f}s。"
          f"\n      TOA CSV:  {csv_path_toa}"
          f"\n      TDOA CSV: {csv_path_tdoa}")
    sys.stdout.flush()

    return results


# ---------- CSV 辅助 ----------

def _prepare_csv(path, K, reset_csv, prefix="TOA"):
    """
    打开/创建 CSV，并写表头。
    prefix: "TOA" 或 "TDOA"，用于列名。
    """
    if reset_csv and os.path.exists(path):
        os.remove(path)
    need_header = not os.path.exists(path)
    f = open(path, "a", newline="", encoding="utf-8")
    w = csv.writer(f)
    if need_header:
        header = ["num_id"] + [f"{prefix}{i}_ns" for i in range(1, K+1)]
        w.writerow(header)
        f.flush()
        try:
            os.fsync(f.fileno())
        except Exception:
            pass
        print(f"[CSV] 写入表头到 {path}: {header}")
        sys.stdout.flush()
    return f, w

def _csv_write_row(csv_w, csv_f, sample_idx, values_ns, K):
    """
    实时写入一行 CSV：
    第1列=样本编号；第2~(K+1)列=值（ns）。若不足K个，用空值补齐。
    """
    row = [int(sample_idx)]
    vals = list(values_ns[:K])
    if len(vals) < K:
        vals += [""] * (K - len(vals))
    row += vals
    csv_w.writerow(row)
    csv_f.flush()
    try:
        os.fsync(csv_f.fileno())
    except Exception:
        pass  # 某些文件系统可能不支持 fsync


# ---------- MUSIC 辅助 ----------

def _pick_topk_localmax(P, K, minsep):
    """从谱 P 中选 K 个局部峰（索引升序），相隔至少 minsep 个粗格点。"""
    P = np.asarray(P)
    order = np.argsort(P)[::-1]   # 从大到小
    chosen = []
    taken = np.zeros_like(P, dtype=bool)

    def is_local_max(i):
        left_ok  = (i == 0) or (P[i] >= P[i-1])
        right_ok = (i == P.size-1) or (P[i] >= P[i+1])
        return left_ok and right_ok

    for idx in order:
        if not is_local_max(idx):
            continue
        if taken[idx]:
            continue
        chosen.append(idx)
        L = max(0, idx - minsep)
        R = min(P.size - 1, idx + minsep)
        taken[L:R+1] = True
        if len(chosen) == K:
            break

    return np.array(sorted(chosen), dtype=int)

def _unwrap_by_period_sorted(tau_sorted, period):
    """tau_sorted 已升序；若相邻差 > period/2，则 ±period 解绕；返回升序。"""
    tau = np.array(tau_sorted, dtype=float)
    for i in range(1, tau.size):
        delta = tau[i] - tau[i-1]
        if delta > 0.5 * period:
            tau[i:] -= period
        elif delta < -0.5 * period:
            tau[i:] += period
    tau.sort()
    return tau


# ------------- 用法示例（请替换为你的真实 data）-------------
if __name__ == "__main__":
    # 假数据示例：请用你的真实 data 替换（复数，形状 (num, 1, symbol, att, 480)）
    num, symbol, att, N = 20, 4, 2, 480
    demo = (np.random.randn(num, 1, symbol, att, N) +
            1j*np.random.randn(num, 1, symbol, att, N)).astype(np.complex64)

    results = delay_music_all(
        demo,
        df=120e3,          # Δf = 120 kHz
        K=11,
        mwin=240,          # 窗口长度（>K）
        taumax=2e-6,       # 扫描到 2 μs
        chunk_size=8,      # 小批量演示
        csv_path_toa="delay_music_results.csv",
        csv_path_tdoa="delay_music_tdoa.csv",
        reset_csv=True     # 演示时重置两张表
    )
    # for i, res in enumerate(results):
    #     if res["ok"]:
    #         print(f"[{i}] TDOA(ns):", np.round(res["tdoa"] * 1e9, 3))
    #     else:
    #         print(f"[{i}] FAIL:", res.get("reason"))