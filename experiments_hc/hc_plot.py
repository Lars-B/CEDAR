import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages


with PdfPages("results/recreated_hc_figs.pdf") as pdf:
    for ds_name in ("zika", "yeast", "h3n2_na_20", "fluA", "m501"):

        input_data = f"results/{ds_name}"

        all_data = []

        for rep in range(1, 11):

            cur_df = pd.read_csv(
                f"{input_data}/{ds_name}_{rep}.tsv",
                sep="\t",
                names=("Type", "LogLik", "NWK"),
                header=None,
                index_col=False
            )

            cur_df["Rep"] = rep
            # relevant_data = cur_df[cur_df["Type"] != "REORDER"].copy()
            relevant_data = cur_df.copy()

            all_data.append(relevant_data)

        df = pd.concat(all_data, ignore_index=True)

        # create per-replicate index
        df["Step"] = df.groupby("Rep").cumcount()
        df["LogLik"] = pd.to_numeric(df["LogLik"], errors="coerce")

        sns.set_context("paper", font_scale=1.3)

        fig, (ax1, ax2) = plt.subplots(
            1,
            2,
            figsize=(8, 6),
            gridspec_kw={"width_ratios": [4, 1]},
            sharex=False
        )

        # --- trajectory plot ---
        sns.lineplot(
            data=df,
            x="Step",
            y="LogLik",
            hue="Rep",
            palette=sns.color_palette("tab10"),
            legend=False,
            ax=ax1
        )

        ax1.set_title(ds_name)
        ax1.set_ylabel("Negative Log-Likelihood")
        ax1.set_xlabel("Step (Excluding Reordering steps)")

        # --- final optima plot ---
        final_vals = (
            df.sort_values("Step")
              .groupby("Rep")
              .tail(1)
        )

        sns.stripplot(
            data=final_vals,
            y="LogLik",
            ax=ax2
        )

        ax2.axhline(final_vals["LogLik"].mean(), ls="--", label="mean")
        ax2.axhline(final_vals["LogLik"].max(), ls="-.", label="max")
        ax2.axhline(final_vals["LogLik"].min(), ls=":", label="min")

        ax2.set_ylabel("Negative Log-Likelihood")
        ax2.set_xlabel("Final Tree")

        # ax2.legend()

        plt.tight_layout()

        pdf.savefig(fig)
        plt.close(fig) 
