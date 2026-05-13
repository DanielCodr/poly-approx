import numpy as np
import matplotlib.pyplot as plt

def read_results(path):
    data = {"methods": []}
    cur = None
    with open(path) as f:
        for line in f:
            tok = line.split()
            if not tok:
                continue
            key = tok[0]
            if key == "FUNCTION":   data["func"]   = tok[1]
            elif key == "INTERVAL": data["a"], data["b"] = float(tok[1]), float(tok[2])
            elif key == "DEGREE":   data["degree"] = int(tok[1])
            elif key == "METHOD":   cur = {"name": tok[1]}; data["methods"].append(cur)
            elif key == "X0":       cur["x0"]     = float(tok[1])
            elif key == "COEFFS":   cur["coeffs"] = [float(v) for v in tok[1:]]
    return data

def horner(coeffs, t):
    result = np.zeros_like(t)
    for c in reversed(coeffs):
        result = result * t + c
    return result

def eval_method(method, x):
    t = x - method["x0"] if method["name"] == "Taylor" else x
    return horner(method["coeffs"], t)

FUNCS = {
    "exp":        np.exp,
    "sin":        np.sin,
    "lawn_p_one": lambda x: np.log(x + 1.0),
}

def main():
    data = read_results("results.txt")
    a, b, deg = data["a"], data["b"], data["degree"]
    x = np.linspace(a, b, 2000)
    f_true = FUNCS[data["func"]](x)

    colors = ["tab:blue", "tab:orange", "tab:green"]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    ax1.plot(x, f_true, "k-", lw=2, label="f(x)", zorder=5)

    rows = []
    for i, m in enumerate(data["methods"]):
        p   = eval_method(m, x)
        err = f_true - p
        sup = np.max(np.abs(err))
        l2  = np.sqrt(np.trapz(err**2, x))
        l1  = np.trapz(np.abs(err), x)
        rows.append((m["name"], sup, l2, l1))
        ax1.plot(x, p, "--", color=colors[i], label=m["name"])
        ax2.plot(x, err, color=colors[i], label=f"{m['name']}  sup={sup:.2e}")

    ax1.set_title(f"{data['func']}  –  degree-{deg} approximations")
    ax1.set_ylabel("y"); ax1.legend(); ax1.grid(alpha=0.3)

    ax2.axhline(0, color="k", lw=0.5)
    ax2.set_xlabel("x"); ax2.set_ylabel("error  f(x) − p(x)")
    ax2.legend(); ax2.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig("approximation_plot.png", dpi=150)
    print("Saved approximation_plot.png")

    header = f"{'Method':<12} {'Sup norm':>14} {'L2 norm':>14} {'L1 norm':>14}"
    sep    = "-" * 58
    lines  = [f"Function: {data['func']}  |  interval [{a}, {b}]  |  degree {deg}", "", header, sep]
    for name, sup, l2, l1 in rows:
        lines.append(f"{name:<12} {sup:>14.6e} {l2:>14.6e} {l1:>14.6e}")
    lines.append(sep)
    table = "\n".join(lines)
    print("\n" + table)
    with open("metrics_table.txt", "w") as f:
        f.write(table + "\n")
    print("Saved metrics_table.txt")

if __name__ == "__main__":
    main()