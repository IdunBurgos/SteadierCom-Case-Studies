
from tkinter.filedialog import test
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

from datetime import datetime
from html import escape
from pathlib import Path
import statsmodels.api as sm
import matplotlib.pyplot as plt

from pathlib import Path
from html import escape

rng = np.random.default_rng(42)

import os

import logging
logging.basicConfig(
    level=logging.INFO, 
    format="%(levelname)-8s | %(message)s",
)


def _find_se_and_rse(population_stats_df,sample_sizes):
    mean_values = population_stats_df["population_mean"]
    std_values = population_stats_df["population_std"]

    se_list = []
    rse_list = []

    for n in sample_sizes:
        se = std_values / np.sqrt(n)
        se.name = n
        rse = se * 100 / mean_values
        rse.name = n

        se_list.append(se)
        rse_list.append(rse)

    se_df = pd.concat(se_list,axis=1)
    se_df.name = "Standard Error"
    rse_df = pd.concat(rse_list,axis=1)
    rse_df.name = "Relative Standard Error"
    return se_df, rse_df

def _find_population_stats(dfs_tot_abs,cutoff=1e-6):

    def population_freq(x):
        x_bool = x>cutoff
        return x_bool.mean()

    population_stats_df = dfs_tot_abs.agg([
                            "mean",
                            "std",
                            population_freq
                            ], axis=1
        )

    population_stats_df.columns = [
            "population_mean",
            "population_std",
            "population_freq",
        ]
    return population_stats_df

def _find_samples_ranks_bootstrap(dfs_tot_abs,sample_sizes,S=20):
    logging.info(f"Starting bootstrapping for calculating ranks for sample sizes: {sample_sizes}. \n " \
    "This might take a while...")
    
    X = dfs_tot_abs.to_numpy()
    rng = np.random.default_rng(42)

    ranks = {}

    for n in sample_sizes:
        print(n)

        ranks[n] = []

        for _ in range(S):

            # sample random columns
            idx = rng.choice(X.shape[1], size=n, replace=False)
            X_sample = X[:, idx]

            # center data on mean
            X_centered = X_sample - X_sample.mean(axis=1, keepdims=True)

            # calculate ranks
            rank = np.linalg.matrix_rank(X_centered)
            ranks[n].append(rank)
        
    ranks_df = pd.DataFrame(ranks).melt()
    ranks_df.columns = ["sample_size","rank"]

    return ranks_df

def _find_population_rank(dfs_tot_abs):

    X = dfs_tot_abs.to_numpy()
    # center data on mean
    X_centered = X - X.mean(axis=1, keepdims=True)

    # calculate ranks
    population_rank = np.linalg.matrix_rank(X_centered)

    return population_rank


def find_samples_statistics(dfs_tot_abs,sample_sizes,cutoff=1e-6,find_ranks=False):
    """
    Function for making sets of variables and finding SE, and RSE of the samples.
    """

    population_stats_df = _find_population_stats(dfs_tot_abs,cutoff)

    se_df, rse_df = _find_se_and_rse(population_stats_df,sample_sizes)

    if find_ranks:
        ranks_df = _find_samples_ranks_bootstrap(dfs_tot_abs,sample_sizes,S=20)
        population_rank = _find_population_rank(dfs_tot_abs)

        return population_stats_df, se_df, rse_df, ranks_df, population_rank

    else:
        return population_stats_df, se_df, rse_df


def plot_ranks(ranks_df,ax):
    ax = sns.lineplot(ranks_df,
             x="sample_size",
             y="rank",
             errorbar="pi",
             ax=ax,
             )
    
    return ax


def plot_overall_se_or_rse(se_or_rse_df,ax=None,title=None,ylabel=None,logy=True,logx=True,show_legend=True):

    ax_given = ax is not None

    if ax is None:
        fig,ax = plt.subplots(figsize=(6,3))

    title_new = title if title else se_or_rse_df.name if se_or_rse_df.name is not None else ""
    ylabel_new = ylabel if ylabel else se_or_rse_df.name if se_or_rse_df.name is not None else ""


    ax = sns.lineplot(se_or_rse_df.melt(),
                 x="variable",
                 y="value",
                 estimator="median",
                 errorbar=("pi", 50),
                 ax=ax,
                 label=f"Median {ylabel_new}",
                 )
    
    # Fixing labels and legends
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(ScalarFormatter())
    if logy:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(ScalarFormatter())

    ax.collections[-1].set_label("Interquartile range")

    if show_legend:
        ax.legend(loc="upper right")
    else:
        ax.get_legend().remove()

    ax.set_title(title_new, fontsize=14)
    ax.set_ylabel(ylabel_new, fontsize=12)
    ax.set_xlabel("Number of samples", fontsize=12)

    if ax_given:
        return ax
    else:
        return fig,ax
    
def plot_lowess(population_mean_ser, se_or_rse_ser, ax, label="", color=None):

    # Get data on logarithmic scale
    y = se_or_rse_ser.map(np.log10)
    x = population_mean_ser.map(np.log10)

    # Defining the lowess line
    smoothed = sm.nonparametric.lowess(exog=x, endog=y, frac=0.2)

    # Plotting lowess line    
    ax.plot(10**smoothed[:, 0], 10**smoothed[:, 1], c=color, label=label)

    return ax

def plot_lowess_scatter(population_mean_ser,se_df, ax=None,title="",xlabel="",xlim=False,ylim=False):
    
    tol = 1e-6
    ax_given = ax is not None
    colors = plt.get_cmap("Set3").colors

    # Get data for the selected sample size
    sample_size = se_df.columns.max()
    n_sample_sizes = se_df.shape[1]
    se_ser = se_df[sample_size].copy()

    # Filter out data below tolerance level
    se_ser = se_ser[population_mean_ser>tol].copy()
    population_mean_ser = population_mean_ser[population_mean_ser>tol].copy()

    # START PLOTTING
    if not ax_given:
        fig,ax = plt.subplots(figsize=(15,5))

    # Plotting scatterplot
    population_mean_ser.name = 0
    se_ser.name = 1
    (
        pd.concat([population_mean_ser, se_ser], axis=1)
    .plot(kind="scatter", alpha=0.1, x=0,y=1,ax=ax, label="Variable")
     )

    n_color = (n_sample_sizes - 1) if n_sample_sizes < len(colors) else 0
    ax = plot_lowess(population_mean_ser, se_ser, ax, label=sample_size, color=colors[n_color])

    # Fixing labels and legends 
    ax.set_ylabel("Uncertainty in mean flux (RSE %)")
    ax.set_xlabel(xlabel=xlabel)
    ax.set_xscale("log")
    ax.set_title(title)

    ax.legend(loc="upper left")

    if xlim:
        ax.set_xlim(xlim)

    if ylim:
        ax.set_ylim(ylim)

    if ax_given:
        return ax
    else:
        return fig,ax



def plot_rse_variable_sample_sizes(se_df,population_mean_ser,ax=None,title="",ylim=False,xlim=False,xlabel=""):

    tol = 1e-6
    ax_given = ax is not None
    if not ax_given:
        fig,ax = plt.subplots(figsize=(15,5))

    colors = plt.get_cmap("Set3").colors
    i=0

    population_mean_new = population_mean_ser[population_mean_ser>tol]
    se_df_new = se_df[population_mean_ser>tol]

    # For each sample size - plot lowess line
    for N in se_df_new.columns:
        se_ser = se_df_new[N]

        plot_lowess(population_mean_new, se_ser, ax, label=str(N), color=colors[i])
    
        i+=1

    # Get data for histogram
    hist, bins = np.histogram(population_mean_new.values, bins=10)
    
    logbins = np.logspace(np.log10(bins[0]),np.log10(bins[-1]),len(bins))
    ax_twin = ax.twinx()

    # Plot histogram for population 
    ax_twin.hist(population_mean_new.values,bins=logbins,alpha=0.1,label="Number of variables")

    # Fixing labels and legends
    ax_twin.set_ylabel("Number of variables")
    ax_twin.set_yscale("log")
    ax_twin.legend(title="Histogram of total 'population'", loc="upper left")

    ax.set_xlabel(xlabel=xlabel)
    ax.set_ylabel("Uncertainty in mean flux (RSE %)")
    ax.set_title(title)
    ax.legend(title = "Lowess line at\n sample size:")
    ax.set_xscale("log")
    
    if ylim:
        ax.set_ylim(ylim)
    if xlim:
        ax.set_xlim(xlim)
    
    if ax_given:
        return ax,ax_twin
    else:
        return fig,(ax,ax_twin)


def highlight_row(x):
    color = 'background-color: yellow'
    df1 = pd.DataFrame('', index=x.index, columns=x.columns)
    row1_index = x[x["Change in RSE [%]"]<-1].index[-1]
    row2_index = x[x["Change in RSE [%]"]>-1].index[0]

    df1.loc[row1_index, :] = color
    df1.loc[row2_index, :] = color
    return df1

def evaluate_improvement_sample_size(datas_std_or_cv,population_mean,population_freq):
    stats = pd.DataFrame.from_dict(datas_std_or_cv)
    stats = stats[(population_mean>population_mean.mean()*1e-2) & (population_freq>1e-2)].mean()

    diff = pd.DataFrame(stats.T.iloc[1:].reset_index(drop=True)-stats.T.iloc[:-1].reset_index(drop=True))
    sample_sizes = list(datas_std_or_cv.keys())
    index_a = sample_sizes[:-1]
    index_b = sample_sizes[1:]
    index = pd.Index(list(zip(index_a,index_b)))
    diff.set_index(keys=index,inplace=True)
    diff_mean = diff.T.mean()
    diff_mean.name="Change in RSE [%]"

    current_rse = stats.T.iloc[1:]
    current_rse.index=index
    current_rse.name = "Current RSE [%]"
    combined = pd.concat([diff_mean,current_rse],axis=1)
    combined.style.apply(highlight_row,axis=None)
    return combined

def load_data_and_preprocess(output_dir):
    logging.info(f"Loading data from {output_dir}...")
    dfs = []
    for d in os.listdir(output_dir):
        if d.endswith(".tsv"):
            df = pd.read_csv(output_dir + str(d),sep="\t",index_col=(0,1))
            dfs.append(df)

    dfs_tot = pd.concat(dfs,axis=1)
    dfs_tot = dfs_tot.T.drop_duplicates().T
    dfs_tot.columns = np.arange(0,dfs_tot.shape[1])

    # Separate positive and degative values
    pos = dfs_tot[dfs_tot>0].dropna(how="all").copy()
    neg = dfs_tot[dfs_tot<0].dropna(how="all").map(abs).copy()

    neg["type"]="neg"
    pos["type"]="pos"
    neg.set_index("type",append=True,inplace=True)
    pos.set_index("type",append=True,inplace=True)

    dfs_tot_abs_nan = pd.concat([pos,neg],axis=0)
    dfs_tot_abs = dfs_tot_abs_nan.fillna(0)

    return dfs_tot, dfs_tot_abs

def process_data(dfs_tot_abs):

    logging.info(f"Processing data (finding standard deviation and coefficient of variance)...")

    # SETTING: sample sizes (change to desired values...)
    sample_sizes = np.array([250*(2**i) for i in np.arange(0,6)])
    sample_sizes_higher_res = np.logspace(1,4,50).astype(int)

    population_stats_df,se_df, rse_df,ranks_df,population_rank = find_samples_statistics(dfs_tot_abs,sample_sizes,cutoff=1e-6,find_ranks=True)
    population_stats_df_higher_res,se_df_higher_res, rse_df_higher_res = find_samples_statistics(dfs_tot_abs,sample_sizes_higher_res,cutoff=1e-6)  


    results = {
        "dfs_tot_abs": dfs_tot_abs,
        "population_stats": population_stats_df,
        "standard_res": {
            "se": se_df,
            "rse": rse_df,
            "sample_ranks":ranks_df,
            "population_rank":population_rank,
        },
        "high_res": {
            "se": se_df_higher_res,
            "rse": rse_df_higher_res,
        },
    }
    return results

def make_report_figures(results, fig_dir):


    # Plot overall SE and RSE
    fig_std_cv,(ax1,ax2) = plt.subplots(1,2,figsize=(14,5))
    ax1 = plot_overall_se_or_rse(results["high_res"]["se"],
                         ax=ax1, 
                         title = "SE at various sample sizes",
                         ylabel="SE")
    ax2 = plot_overall_se_or_rse(results["high_res"]["rse"], 
                         ax=ax2,
                         title = "RSE at various sample sizes",
                         ylabel="RSE [%]")
    
    ax1.set_xlim([1e1,1e4])
    ax2.set_xlim([1e1,1e4])

    fig_std_cv.tight_layout()
    fig_std_cv.savefig(os.path.join(fig_dir,"fig_std_cv.png"),dpi=600, bbox_inches='tight')
    plt.close(fig_std_cv)


    # Plot ranks
    fig_rank,ax = plt.subplots(1,1,figsize=(6,5))
    ax = plot_ranks(results["standard_res"]["sample_ranks"],
                    ax=ax,
                    )
    fig_rank.savefig(os.path.join(fig_dir,"fig_rank.png"),dpi=600, bbox_inches='tight')
    plt.close(fig_rank)

    # Plot variable-dependent RSE
    fig_flux_sample,axs = plt.subplots(2,2,figsize=(12,8), 
                constrained_layout=True,
                gridspec_kw={
                "height_ratios": [2, 1],       # top row 3x the height of bottom row
                "hspace": 0.01,                # vertical spacing
                "wspace": 0.01                 # horizontal spacing
            })

    ax1,ax2,ax3,ax4 = axs.flatten()
    ax1,ax1_twin = plot_rse_variable_sample_sizes(results["standard_res"]["rse"],
                                         results["population_stats"]["population_mean"],
                                         ax=ax1,
                                         title="Mean flux vs RSE",
                                         xlabel="Mean flux",
                                         )
    ax2,ax2_twin = plot_rse_variable_sample_sizes(results["standard_res"]["rse"],
                                         results["population_stats"]["population_freq"],
                                         ax=ax2,
                                         title="Frequency vs RSE",
                                         xlabel="Frequency of observation",
                                         )
    ax1_twin.set_ylim([1e0,1e3])
    ax2_twin.set_ylim([1e0,1e3])

    ylim_1 = ax1.get_ylim()
    ax3 = plot_lowess_scatter(results["population_stats"]["population_mean"],
                            results["standard_res"]["rse"],
                            ax=ax3,
                            title="",
                            xlabel="Mean flux",
                            #xlim=[1e-7,10],
                            ylim=[ylim_1[0],ylim_1[1]/2],
                            )
    ylim_2 = ax2.get_ylim()
    ax4 = plot_lowess_scatter(results["population_stats"]["population_freq"],
                            results["standard_res"]["rse"],
                            ax=ax4,
                            title="",
                            xlabel="Frequency of observation",
                            #xlim=[1e-5,5],
                            ylim=[ylim_2[0],ylim_2[1]/2]
                            )

    #fig_flux_sample.tight_layout()
    fig_flux_sample.savefig(os.path.join(fig_dir,"fig_flux_sample.png"),dpi=600, bbox_inches='tight')
    plt.close(fig_flux_sample)


def make_report(results,output_dir,ecoli_or_gut="Venturelli2018"):

    html_dir = os.path.join("html_reports/",ecoli_or_gut,output_dir.split("/")[-2])
    fig_dir = os.path.join(html_dir, "figures")

    os.makedirs(fig_dir,exist_ok=True)

    dfs_tot_abs = results["dfs_tot_abs"]

    # Prepare tables
    population_mean = results["population_stats"]["population_mean"]
    overall_results = pd.Series({"Mean of 'population' means":population_mean.mean(),
                    "Median of 'population' means":population_mean.median(),
                    "Rank of total population matrix": results["standard_res"]["population_rank"]
                })
        
    overall_results_df = pd.DataFrame(overall_results).reset_index()
    overall_results_df.columns = ["metric","value"]

    # Make figures 
    make_report_figures(results, fig_dir)

    r = HTMLReport("Effect of sample size on SteadierCom result","")

    r.add_heading(f"General results across {dfs_tot_abs.shape[1]} samples")
    r.add_paragraph("As a basis for this analysis we calculate some general properties of our data. \n"\
                    f"We have <b>{dfs_tot_abs.shape[1]} samples</b> and <b>{dfs_tot_abs.shape[0]} metabolite-member interactions (variables)</b>, which is assumed to be a larger number than what in most cases will be necessary to perform." \
                    " This therefore serves as an approximate to the 'population'.\n" \
                    "<b>SteadierCom</b> takes a number of samples, a batch, and gives the user the mean value of each variable from this batch. Based on the sample mean of "\
                    "the 'population' dataset described above, the following results show the max, median and mean flux of the variables:",
                    escape_html=False
                    )
    #r.add_table(overall_results_df)
    r.add_html(
    overall_results_df.to_html(
        border=0,
        classes="table",
        index=True,
        float_format=lambda x: f"{x:.6f}"
    ))

    r.add_heading("Standard error (SE) and relative standard error (RSE)")

    r.add_heading("SE and RSE vs batch size",level=3)    

    r.add_paragraph("This figure shows the change in standard error of the mean (SE) and relative standard error (RSE) when batch size increases (has more samples)."\
                    " A low SE means that the results from simulations with a similar number of samples are quite similar.")

    r.add_image(os.path.join("figures",              
                             "fig_std_cv.png"), 
                            caption="Change in SE at various batch sizes", 
                            width=None)
    

    r.add_heading("RSE at different means and frequencies of variable observations",level=3)
    r.add_paragraph("The metabolite-member interactions (variables) will have different mean values. It is also expected that "\
                    "some samples will give a non-zero value of a metabolite-member interactions, while others will not. From this we can both calculate the mean of the "\
                    "variable in the batch and also the frequency that the interaction was observed. In this part of the report, study RSE as a function of the mean flux across"\
                    " all batches (mean of means, left plot) and as a function of frequency across all batches (mean of frequencies, right plot)."
                    )

    r.add_image(os.path.join("figures",
                             "fig_flux_sample.png"), 
                            caption="Change in RSE at various sample sizes. The lines are made with statsmodel lowess and represent the scatterplot created by plotting the "\
                                    f" mean and RSE of each variable at different batch sizes. The histogram shows the underlying distribution in the {dfs_tot_abs.shape[1]} "\
                                    "samples, i.e. ~population mean or frequency of each variable.", 
                            width=None)
    
    r.add_heading("Bootstrapping for calculating ranks at different sample sizes")
    r.add_paragraph("In order to evaluate the effect of increasing sample size we have created <i><b>S</b></i> batches of <i><b>N</b></i> samples. We assess the similarity between these batches "\
                    "by computing the rank of each sampled solution.",
                    escape_html=False
                    )
    
    r.add_paragraph("The <i><b>S</b></i>=20 batches were created using bootstrapping with replacement at various <i><b>N</b></i> values.",
                    escape_html=False
                    )
    r.add_paragraph("This figure shows the change in rank when batch size increases (has more samples), and how increasing number of samples corresponds to more solutions.")

    r.add_image(os.path.join("figures",              
                             "fig_rank.png"), 
                            caption="Effect of sample size on rank", 
                            width=None)

    

    r.save(os.path.join(html_dir,"report.html"))



class HTMLReport:
    def __init__(self, title="Report", author=None):
        self.title = title
        self.author = author or ""
        self.blocks = []


    def _wrap(self):
        return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{escape(self.title)}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
  :root {{ --fg:#111; --muted:#666; --bg:#fff; --card:#fafafa; --accent:#0b5fff; }}
  .report {{
    font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif;
    color: var(--fg);
    background: var(--bg);
    margin: 24px;
  }}
  header {{ margin-bottom: 24px; }}
  h1 {{ margin: 0 0 4px 0; }}
  h2 {{ margin-top: 28px; }}
  p, li {{ line-height: 1.55; }}
  .meta {{ color: var(--muted); font-size: 0.9rem; }}
  .card {{ background:var(--card); border:1px solid #eee; border-radius:12px; padding:16px; margin: 14px 0; }}
  .img {{ text-align:center; }}
  .img img {{ max-width:100%; height:auto; border-radius:12px; }}
  figure {{ margin:0; }}
  figcaption {{ color:var(--muted); font-size:0.9rem; margin-top:6px; }}
  table {{ border-collapse: collapse; width:50%; }}
  th, td {{ border:1px solid #e6e6e6; padding:8px 10px; text-align:left; }}
  th {{ background:#f4f6ff; }}
  code {{ background:#f6f8fa; padding:2px 6px; border-radius:6px; }}
  .kpi {{ display:inline-block; padding:12px 14px; margin:6px 8px 6px 0; background:#f7f7f7; border:1px solid #eee; border-radius:12px; }}
  .kpi b {{ font-size:1.15rem; }}
</style>
</head>
<body>
  <div class="report">
    <header>
      <h1>{escape(self.title)}</h1>
      <div class="meta">Generated {datetime.now().strftime("%Y-%m-%d %H:%M")} {("· " + escape(self.author)) if self.author else ""}</div>
    </header>
    {"".join(self.blocks)}
  </div>
</body>
</html>"""

    def add_heading(self, text, level=2):
        self.blocks.append(f"<h{level}>{escape(text)}</h{level}>")


    def add_paragraph(self, text, escape_html=True):
        if escape_html:
            from html import escape
            text = escape(text)
        self.blocks.append(f"<p>{text}</p>")

    def add_kpi(self, label, value):
        self.blocks.append(f'<div class="kpi"><div>{escape(label)}</div><b>{escape(str(value))}</b></div>')

    def add_image(self, path, caption=None, width=None):
        path = str(path)
        style = f' style="max-width:{int(width)}px"' if width else ""
        cap = f"<figcaption>{escape(caption)}</figcaption>" if caption else ""
        self.blocks.append(f'''
        <div class="card img">
          <figure>
            <img src="{escape(path)}"{style} loading="lazy" />
            {cap}
          </figure>
        </div>
        ''')

    def add_table(self, data, caption=None):
        # data: pandas.DataFrame OR list[dict] OR list[list] with header
        html = None
        if isinstance(data, pd.DataFrame):
            html = data.to_html(
                border=0,
                classes="table",
                index=True,
                float_format=lambda x: f"{x:.6f}"
            )
        elif hasattr(data, "to_html"):
            html = data.to_html()

        if html is None:
            # Fallbacks for lists/dicts
            rows = []
            if isinstance(data, list) and data and isinstance(data[0], dict):
                headers = list({k for row in data for k in row.keys()})
                head = "".join(f"<th>{escape(str(h))}</th>" for h in headers)
                for row in data:
                    cells = "".join(f"<td>{escape(str(row.get(h,'')))}</td>" for h in headers)
                    rows.append(f"<tr>{cells}</tr>")
            elif isinstance(data, list) and data and isinstance(data[0], (list, tuple)):
                headers = data[0]
                head = "".join(f"<th>{escape(str(h))}</th>" for h in headers)
                for row in data[1:]:
                    cells = "".join(f"<td>{escape(str(c))}</td>" for c in row)
                    rows.append(f"<tr>{cells}</tr>")
            else:
                # last resort: single-column
                head = "<th>Value</th>"
                rows = [f"<tr><td>{escape(str(x))}</td></tr>" for x in (data if isinstance(data, list) else [data])]
            html = f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"

        card = f'<div class="card">{html}'
        if caption:
            card += f"<div class='meta' style='margin-top:8px'>{escape(caption)}</div>"
        card += "</div>"
        self.blocks.append(card)

    def add_html(self, raw_html):
        self.blocks.append(raw_html)

    def save(self, path="report.html"):  
        Path(path).write_text(self._wrap(), encoding="utf-8")