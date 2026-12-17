
import numpy as np
import pandas as pd

from matplotlib.patches import Rectangle
from matplotlib.patches import Patch

import matplotlib.pyplot as plt
from pycirclize import Circos
import seaborn as sns

from .steadiercom_samples_processing import data_ReceiverOrDonor,data_for_links 

import logging
logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)


def validate_simulated_data(steadiercom_samples_preprocessed,metclass2color_dict,metric):
    # Check that the columns that are referenced in steadiercom_samples_preprocessed exist
    
    required_columns = ["donor", "receiver", "super_class","frequency", metric]
    for col in required_columns:
        if col not in steadiercom_samples_preprocessed.columns:
            raise ValueError(f"Column {col} not found in steadiercom_samples_preprocessed columns.")


    super_classes = steadiercom_samples_preprocessed.super_class.unique()
    for class_ in super_classes:
        if class_ not in metclass2color_dict.keys():
            raise ValueError(f"Super class {class_} not found in metabolite class color dictionary.")


def validate_relative_abundance_data(experimental_abundance):
    # Check that the columns that are referenced in experimental_abundance exist
    required_columns_abundance = ["community", "member", "relative_abundance"]
    for col in required_columns_abundance:
        if col not in experimental_abundance.columns:
            raise ValueError(f"Column {col} not found in experimental_abundance columns.")
        
def validate_data(steadiercom_samples_preprocessed, experimental_abundance, metric):

    validate_simulated_data(steadiercom_samples_preprocessed, metric)
    validate_relative_abundance_data(experimental_abundance)

    # Check that the members in experimental_abundance and steadiercom_samples_preprocessed match
    exp_members = set(experimental_abundance.member.unique())
    sim_members = set(list(steadiercom_samples_preprocessed.donor.unique())+list(steadiercom_samples_preprocessed.receiver.unique())) - {"environment"}

    if not sim_members.issubset(exp_members):
        raise ValueError(f"Members in steadiercom_samples_preprocessed is not a subset of members in experimental_abundance. Members in experimental_abundance: {exp_members}. Members in steadiercom_samples_preprocessed: {sim_members}.")
    
    if metric!="mass_rate*frequency":
        logging.warning(f"{metric} is not yet supported. Links in the circos plot are scaled assuming that the metric is based on mass rate.")
            

def circos_plot_process_data(steadiercom_samples_preprocessed,experimental_abundance,metclass2color_dict,metric="mass_rate*frequency"):
    """
    This function processes the data for the circos plot and creates a list of links.

    Input:
    steadiercom_samples_preprocessed: Simulation results DataFrame (SteadierCom assumed) with additional columns for analysis: super_class (for compound grouping), and a mass rate metric
    experimental_abundance: Experimental abundance DataFrame with the following columns: (community, member, relative_abundance). 
    metric: Metric to use for analysis which should be based on mass rate for links to be scaled correctly. (default: "mass_rate*frequency")

    Output:
    links: List of links for the circos plot
    members: List of members (sorted according to relative abundance)

    """
    
    # sort the members according to relative abundance
    members = experimental_abundance.sort_values("relative_abundance",ascending=False).member.values

    # remove all data related to environment
    steadiercom_crossfeeding = steadiercom_samples_preprocessed.query("donor != 'environment' & receiver != 'environment'")
   
    # Aggregate results by donor, receiver, and super_class
    steadiercom_crossfeeding = (
        steadiercom_crossfeeding
        .groupby(["donor","receiver","super_class"])
        .sum()[metric]
        .reset_index()
        )
    steadiercom_crossfeeding.donor = steadiercom_crossfeeding.donor.astype("category")
    steadiercom_crossfeeding.donor = steadiercom_crossfeeding.donor.cat.set_categories(members)
    steadiercom_crossfeeding.receiver = steadiercom_crossfeeding.receiver.astype("category")
    steadiercom_crossfeeding.receiver = steadiercom_crossfeeding.receiver.cat.set_categories(members)
    steadiercom_crossfeeding.super_class = steadiercom_crossfeeding.super_class.astype("category")
    steadiercom_crossfeeding.super_class = steadiercom_crossfeeding.super_class.cat.set_categories(
    list(metclass2color_dict)
    )

    steadiercom_crossfeeding = steadiercom_crossfeeding.sort_values(["donor","receiver","super_class"],ascending=[False,True,True]).copy()

    links = data_for_links(steadiercom_crossfeeding,members,metric=metric)
    return links,members


def data_uptake_prod(steadiercom_samples_preprocessed,experimental_abundance,metclass2color_dict,community_id=False,only_media=False,metric="mass_rate*frequency"):
    """
    Prepare data for uptake/production plotting.

    Parameters
    ----------
    steadiercom_samples_preprocessed: pd.DataFrame
        Preprocessed SteadierCom samples data.
    experimental_abundance: pd.DataFrame
        Experimental abundance data.
    community_id: bool
        Whether to filter by community ID.
    only_media: bool
        Whether to include only media data.
    metric: str
        The metric to use for analysis.

    Returns
    ---------
    data_receiver_df: pd.DataFrame
        Data for the receivers.
    data_donor_df: pd.DataFrame
        Data for the donors.
    community_abundance: pd.DataFrame
        Abundance data for the specified community.
    """

    if community_id:
        steadiercom_samples_preprocessed_copy = steadiercom_samples_preprocessed.query("community == @community_id")
        community_abundance = experimental_abundance.query("community == @community_id").copy()
    else:
        steadiercom_samples_preprocessed_copy = steadiercom_samples_preprocessed.copy()
        community_abundance = experimental_abundance.copy()

    # DATA CONSUMERS
    data_receiver_df = data_ReceiverOrDonor(steadiercom_samples_preprocessed_copy,"receiver",only_media=only_media,metric=metric)

    # DATA PRODUCERS
    data_donor_df = data_ReceiverOrDonor(steadiercom_samples_preprocessed_copy,"donor",only_media=only_media,metric=metric)

    # DATA FOR ABUNDANCE "PLOT
    community_abundance = community_abundance.sort_values(by="relative_abundance",ascending=False).set_index("member")

    ## Sort dataframes

    # Order members according to relative abundance
    data_receiver_df = data_receiver_df.reindex(
        columns=community_abundance.index, fill_value=0
    )

    data_donor_df = data_donor_df.reindex(
        columns=community_abundance.index, fill_value=0
    )

    # Order super classes according to color dictionary
    data_receiver_df = data_receiver_df.reindex(
        [c for c in metclass2color_dict if c in data_receiver_df.index]
    )

    data_donor_df = data_donor_df.reindex(
        [c for c in metclass2color_dict if c in data_donor_df.index]
    )

    return data_receiver_df,data_donor_df,community_abundance


def _legend_handles(compounds, members, metclass2color_dict, member2color_dict):
    """Build unique handles in color-dictionary order from available labels."""
    compounds, members = set(compounds), set(members)
    return (
        [Patch(color=color, label=c, alpha=0.8)
         for c, color in metclass2color_dict.items() if c in compounds],
        [Patch(color=color, label=m)
         for m, color in member2color_dict.items() if m in members],
    )


def _add_legends(targets, handles, fontsize=15, anchors=(None, None)):
    """Place legends on figures or axes, retaining both when axes are shared."""
    legends = []
    for target, group, title, anchor in zip(
        targets, handles, ("Compound", "Member"), anchors
    ):
        legend = target.legend(
            handles=group, loc="upper left", bbox_to_anchor=anchor,
            title=title, fontsize=fontsize, title_fontsize=fontsize,
            frameon=False, alignment="left",
        )
        legends.append(legend)
    if targets[0] is targets[1] and hasattr(targets[0], "get_legend"):
        targets[0].add_artist(legends[0])
    return tuple(legends)


def make_combined_legend(
    compounds, members, metclass2color_dict, member2color_dict,
    fontsize=15,
):
    """Create and return a standalone two-column legend figure.

    Labels are deduplicated and ordered by their color dictionaries; dictionary
    entries absent from the data are omitted. The caller saves and closes the
    returned figure.
    """
    handles = _legend_handles(
        compounds, members, metclass2color_dict, member2color_dict
    )
    fig, axs = plt.subplots(1, 2, figsize=(8, 5))
    for ax in axs:
        ax.axis("off")
    legends = _add_legends(axs, handles, fontsize)
    # Allow long labels to determine each column's width without overlap.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    widths = [legend.get_window_extent(renderer).width / fig.dpi
              for legend in legends]
    heights = [legend.get_window_extent(renderer).height / fig.dpi
               for legend in legends]
    padding, gap = 0.1, 0.3
    width = sum(widths) + gap + 2 * padding
    height = max(heights) + 2 * padding
    fig.set_size_inches(width, height)
    for ax, legend, left, column_width in zip(
        axs, legends, (padding, padding + widths[0] + gap), widths
    ):
        ax.set_position([left / width, padding / height,
                         column_width / width, max(heights) / height])
        legend.borderaxespad = 0
    return fig


def plot_circos_plot(
    links, members, metclass2color_dict, member2color_dict, fontsize=15,
    move_legend=0, extra_compounds=None, legend=True,
):
    """Plot crossfeeding links, optionally with compound and member legends.

    Always return ``(fig, compounds, members)``. Labels are unique lists in
    color-dictionary order. ``extra_compounds`` adds labels to the compound
    legend/returned list; ``move_legend`` shifts embedded legends vertically.
    Set ``legend=False`` to create the legends separately with
    :func:`make_combined_legend`.
    """
    sectors = {member: 1 for member in members}
    circos = Circos(sectors, space=5)
    for sector in circos.sectors:
        sector.add_track((95, 100)).axis(fc=member2color_dict[sector.name])

    classes = set()
    for source, target, class_ in links:
        if class_ not in metclass2color_dict:
            raise ValueError(
                f"Class {class_} not found in metabolite class color dictionary."
            )
        color = metclass2color_dict[class_]
        circos.link(source, target, direction=1, color=color, ec=color,
                    arrow_length_ratio=0.15, allow_twist=False)
        classes.add(class_)
    if extra_compounds is not None:
        classes.update(extra_compounds)
    compounds = [c for c in metclass2color_dict if c in classes]
    members = [m for m in member2color_dict if m in sectors]
    fig = circos.plotfig(figsize=(6, 6))
    if legend:
        handles = _legend_handles(
            compounds, members, metclass2color_dict, member2color_dict
        )
        _add_legends(
            (circos.ax, circos.ax), handles, fontsize,
            anchors=((1, 1.1 + move_legend), (1, 0.6 + move_legend)),
        )
    plt.close(fig)
    return fig, compounds, members


def plot_uptake_prod(data_receiver_df,data_donor_df,community_abundance,metclass2color_dict,member2color_dict,title=None,legend=True):
    """Plot abundance, production and uptake, with optional embedded legends.

    Always return ``(fig, compounds, members)`` as unique lists in color-
    dictionary order. Compounds reflect the existing flux threshold; members
    reflect the member color strip. Use ``legend=False`` and pass the returned
    labels to :func:`make_combined_legend` to create a separate legend.
    """
    
    fig, axs = plt.subplots(4,gridspec_kw={'height_ratios': [1,3,0.5, 3]},figsize=(12,10),sharex=True)

    # Relative abundance
    community_abundance = community_abundance.reset_index()

    community_abundance.plot(ax=axs[0],kind="line",x="member",y="relative_abundance",ylabel="",xlabel="",color="red",style='o-',markersize=15,lw=4)
    axs[0].set_xticks([])
    axs[0].tick_params(labelsize=22)
    axs[0].get_legend().remove()
    axs[0].set_title("Relative \n abundance",x=-.13,y=-0.2,fontsize=22,rotation=90)


    # Producing bars
    data_donor_df = data_donor_df.loc[data_donor_df.sum(axis=1)>1e-20,:].copy()
    data_donor_df.transpose().plot(kind="bar",ax=axs[1],color = metclass2color_dict,legend=None,stacked=True,alpha=0.8)
    axs[1].set_xticks([])
    axs[1].tick_params(labelsize=22)
    axs[1].set_xlabel('')
    axs[1].set_title("Production \n [mg/(h*g$_{bio}$)]",x=-.13,y=0.1,rotation=90,fontsize=22)

    # Member colors
    xticks_labels = data_receiver_df.columns
    xticks = np.arange(0,len(xticks_labels))
    
    axs[2].set_yticks([])
    axs[2].set_xticks(xticks)

    members_specific = []

    for i,x in enumerate(xticks_labels):
        patch=Rectangle((i-0.5, 0),1, 1, color=member2color_dict[x])
        members_specific.append(x)
        axs[2].add_patch(patch)
    axs[2].set_xticks([])

    plt.subplots_adjust(left=0.1,
                        bottom=0.1, 
                        right=0.9, 
                        top=0.9, 
                        wspace=0.1, 
                        hspace=0.05)
                        
    axs[2].set_xticks([])

    # Consuming bars
    data_receiver_df = data_receiver_df.loc[data_receiver_df.sum(axis=1)>1e-20,:].copy() # TO-DO: Figure out why this is necessary
    data_receiver_df.transpose().apply(lambda x: (-1)*x).plot(kind="bar",ax=axs[3],color=metclass2color_dict,legend=None,stacked=True,alpha=0.8)
    axs[3].set_xticks([])
    axs[3].tick_params(labelsize=22)
    axs[3].set_xlabel('')
    axs[3].set_title("Consumption \n [mg/(h*g$_{bio}$)]",x=-.13,y=0.1,fontsize=22,rotation=90)

    compounds_present = set(data_donor_df.index) | set(data_receiver_df.index)
    compounds = [c for c in metclass2color_dict if c in compounds_present]
    members = [m for m in member2color_dict if m in members_specific]
    if legend:
        handles = _legend_handles(
            compounds, members, metclass2color_dict, member2color_dict
        )
        _add_legends((fig, fig), handles,
                     anchors=((0.9, 0.8), (0.9, 0.5)))
    if title is not None:
        fig.suptitle(title, fontsize=30)
    plt.close(fig)
    return fig, compounds, members



def _crop_white_margins(image, threshold=0.98):

    """
    Find non-white areas in the image.
    """
    occupied = np.any(image[..., :3] < threshold, axis=-1)

    if image.shape[-1] == 4:
        occupied &= image[..., 3] > 0

    rows, columns = np.nonzero(occupied)

    if rows.size:
        image = image[
            rows.min():rows.max() + 1,
            columns.min():columns.max() + 1
        ]

    return image

def combined_figure(steadier_sample,experimental_abundance,metclass2color_dict,member2color_dict,community_id,path = "Figures/circos_plots_2_1/",move_legend=0):
    """Save bar, circos, standalone legend, and combined PNGs for one community.

    The combined figure contains panels A/B and a shared legend. ``path`` is
    the output filename prefix (normally a directory ending in a slash).
    ``move_legend`` is retained for compatibility; legends now have their own
    panel, so it no longer affects this layout.
    """

    # make uptake/production plot
    data_receiver_df, data_donor_df, community_abundance = data_uptake_prod(
        steadier_sample, experimental_abundance, metclass2color_dict,
        community_id=community_id, only_media=False,
    )
    bar_fig, bar_compounds, bar_members = plot_uptake_prod(
        data_receiver_df, data_donor_df, community_abundance,
        metclass2color_dict, member2color_dict, legend=False,
    )
    bar_fig.savefig(path + "bar_" + community_id + ".png",
                    bbox_inches="tight", dpi=300)

    if community_id:
        steadier_sample = steadier_sample.query("community == @community_id")
        experimental_abundance = experimental_abundance.query(
            "community == @community_id"
        )


    # make circos plot
    links, members = circos_plot_process_data(
        steadier_sample, experimental_abundance, metclass2color_dict
    )
    circos_fig, circos_compounds, circos_members = plot_circos_plot(
        links, members, metclass2color_dict, member2color_dict, legend=False,
    )
    circos_fig.savefig(path + "circos_" + community_id + ".png",
                       bbox_inches="tight", dpi=300)


    # make combined legend
    compounds = set(bar_compounds) | set(circos_compounds)
    members = set(bar_members) | set(circos_members)
    legend_fig = make_combined_legend(
        compounds, members, metclass2color_dict, member2color_dict,
    )


    legend_fig.savefig(path + "legend_" + community_id + ".png",
                        bbox_inches="tight", dpi=300)

    plt.close(legend_fig)

    fig, axs = plt.subplots(
        1, 3, figsize=(28, 10), gridspec_kw={"width_ratios": [12, 8, 8]}
    )

    for ax, name, title in zip(axs[:2], ("bar", "circos"), ("A", "B")):
        image = plt.imread(path + name + "_" + community_id + ".png")
        if name == "circos":
            image = _crop_white_margins(image)
        ax.imshow(image)
        ax.axis("off")
        ax.set_title(title, loc="left", fontsize=23, weight="bold")

    axs[2].imshow(plt.imread(path + "legend_" + community_id + ".png"))
    axs[2].axis("off")
    # Place the images against their shared panel boundary instead of centering
    # them in fixed-width slots, which leaves a large gap around square plots.
    axs[1].set_anchor("E")
    axs[2].set_anchor("W")
    fig.tight_layout(w_pad=0.5)
    fig.savefig(path + "combined_" + community_id + ".png", dpi=300,
                bbox_inches="tight")
    plt.show()
    plt.close(fig)




def plot_inter_bars(steadier_sample,translate_dict, metclass2color_dict,metric="mass_rate*frequency",legend=True):

    sim_inter_res = steadier_sample.query("receiver != 'environment' & donor != 'environment'")

    df = (
        sim_inter_res
        .groupby(by=["super_class","compound"])[metric]
        .sum()
        .sort_values(ascending=False)
        .reset_index()
        )


    fig,ax = plt.subplots(1,1,figsize=(4,3))

    df["compound"] = df["compound"].map(translate_dict)
    sns.barplot(df.head(15),x="compound",y=metric,hue="super_class",palette=metclass2color_dict,ax=ax,legend=legend)

    ax.tick_params(axis='x', rotation=90)

    ax.set_xlabel("Compound")

    if metric == "mass_rate*frequency":
        ax.set_ylabel("Mass Flow [mg/(h*$g_{bio}$)]")

    elif metric == "frequency":
        ax.set_ylabel("Cumulative Frequency")

    if legend:
        sns.move_legend(ax, "upper left",title="Interaction" ,bbox_to_anchor=(1.0, 1.0),)

    return fig,ax


def plot_inter_heatmap(steadier_sample,member_order,member2color_dict):



    sim_inter_res = steadier_sample.query("receiver != 'environment' & donor != 'environment'")

    df = (
        sim_inter_res
        .groupby(by=["donor","receiver"])["frequency"]
        .sum()
        .sort_values(ascending=False)
        .reset_index()
        )
    df2 = (
        df.pivot_table(index=["receiver"],columns=["donor"],values="frequency")
        .fillna(0)
        .reindex(
            index=member_order,
            columns=member_order,
            fill_value=0
        )
    )

    color_series = pd.Series(member2color_dict)

    g = sns.clustermap(
        df2.T,
        cmap="binary",
        cbar_pos=(0.95,0.8,0.05,0.2),
        col_cluster=False,
        row_cluster=False,
        col_colors=color_series,
        row_colors=color_series,
        dendrogram_ratio=0.01,
        figsize=(5,5)
    )

    g.ax_heatmap.yaxis.tick_left()
    g.ax_heatmap.tick_params(axis="y", pad=15, rotation=0) 

    g.ax_heatmap.xaxis.tick_top()
    g.ax_heatmap.tick_params(axis="x", pad=15, rotation=0)

    g.ax_row_dendrogram.set_visible(False)
    g.ax_col_dendrogram.set_visible(False)  
    g.ax_heatmap.set_ylabel("Donor", labelpad=15,size=16)
    g.ax_heatmap.yaxis.set_label_position("left")
    g.ax_heatmap.set_xlabel("Receiver", labelpad=15,size=16)
    g.ax_heatmap.xaxis.set_label_position("top")
    
    ax = g.ax_heatmap
    ax.tick_params(axis="both", labelsize=12)

    return g.figure,ax