#!/usr/bin/env python3
"""Export endpoint usage for all genes and build panels for configured genes."""
import argparse
import gzip
from pathlib import Path
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
import numpy as np
import pandas as pd
import yaml


END_KEYS = ['gene_ID', 'chrom', 'strand', 'end_1based']
SITE_KEYS = ['annot_gene_name', *END_KEYS]
ABUNDANCE_KEYS = ['gene_ID', 'transcript_ID', 'annot_gene_name']
TRANSCRIPT_ID = re.compile(r'\btalon_transcript "(\d+)"')
SAMPLE_TABLE_COLUMNS = {'samplename': 'sample', 'Condition': 'condition', 'Biorep': 'replicate'}


def load_sample_metadata(abundance_path, sampletable_path, colors):
    """Use the sample table to identify sample columns and their conditions."""
    columns = pd.read_csv(abundance_path, sep='\t', nrows=0).columns
    table = pd.read_csv(sampletable_path, sep='\t', dtype=str, keep_default_na=False)

    # validate sampletable format
    if missing := SAMPLE_TABLE_COLUMNS.keys() - set(table.columns):
        raise ValueError(f'Missing sampletable columns: {", ".join(sorted(missing))}')
    table = table[list(SAMPLE_TABLE_COLUMNS)]
    for name in table:
        if table[name].str.strip().eq('').any():
            raise ValueError(f'Blank {name} in sample table')
    if duplicates := table.loc[table.samplename.duplicated(), 'samplename'].unique().tolist():
        raise ValueError(f'Duplicate samplename entries in sample table: {", ".join(duplicates)}')

    table_samples = set(table.samplename)

    # validate counts table sample columns
    if absent := table_samples - set(columns):
        raise ValueError(f'Sampletable entries missing from abundance columns: {", ".join(sorted(absent))}')
    # Ignore columns not listed in the table and preserve the abundance column order
    sample_columns = [name for name in columns if name in table_samples]
    metadata = table.set_index('samplename').loc[sample_columns].reset_index().rename(columns=SAMPLE_TABLE_COLUMNS)
    if missing := colors.keys() - set(metadata.condition):
        raise ValueError(f'Configured conditions missing from sample table: {", ".join(sorted(missing))}')
    return metadata.loc[metadata.condition.isin(colors)]


def load_counts(abundance_path, gtf_path, metadata, genes):
    """Read all counts and join to exact 3′ coordinates, validating requested genes."""
    samples = metadata['sample'].tolist()
    columns = [*ABUNDANCE_KEYS, *samples]
    abundance = pd.read_csv(abundance_path, sep='\t', usecols=columns, keep_default_na=False)
    if missing := set(genes) - set(abundance.annot_gene_name):
        raise ValueError(f'No TALON abundance rows for: {", ".join(sorted(missing))}')

    # Scan the GTF for transcripts represented in the abundance table.
    wanted = set(abundance.transcript_ID)
    ends = []
    open_gtf = gzip.open if gtf_path.suffix == '.gz' else open
    with open_gtf(gtf_path, 'rt') as handle:
        for line in handle:
            if line.startswith('#') or '\ttranscript\t' not in line:
                continue
            chrom, _, feature, start, end, _, strand, _, attributes = line.split('\t', 8)
            if feature != 'transcript':
                continue
            match = TRANSCRIPT_ID.search(attributes)
            if match and (transcript_id := int(match[1])) in wanted:
                ends.append((transcript_id, chrom, strand, int(end if strand == '+' else start)))
    coordinates = pd.DataFrame(ends, columns=['transcript_ID', *END_KEYS[1:]])
    del ends, wanted

    # Only transcripts with GTF coordinates contribute to endpoint usage.
    transcripts = abundance.merge(coordinates, on='transcript_ID')
    del abundance, coordinates
    if missing := set(genes) - set(transcripts.annot_gene_name):
        raise ValueError(f'No GTF transcript records match the TALON IDs for: {", ".join(sorted(missing))}')

    # sum the 3'-merged transcripts
    sites = transcripts.groupby(SITE_KEYS, as_index=False)[samples].sum()
    return sites


def group_ends(sites, samples, window_bp):
    """Sum counts over non-overlapping endpoint groups anchored at their lowest coordinate."""
    # A window of 1 preserves exact endpoints, as specified by the configuration.
    if window_bp == 1:
        return sites

    # Sort endpoints by coordinate within each gene, chromosome, and strand.
    grouped = sites.sort_values(SITE_KEYS)
    anchors = []
    previous = None
    for name, gene_id, chrom, strand, coordinate in grouped[SITE_KEYS].itertuples(index=False, name=None):
        key = (name, gene_id, chrom, strand)
        # Start a new group when the key changes or the span from the first endpoint exceeds the window.
        if key != previous or coordinate - anchor > window_bp:
            previous, anchor = key, coordinate
        anchors.append(anchor)
    # Assign each endpoint its group's lowest coordinate before summing sample counts.
    grouped['end_1based'] = anchors
    return grouped.groupby(SITE_KEYS, as_index=False)[samples].sum()


def endpoint_usage(sites, metadata):
    """Return replicate usage and unweighted condition means in percent."""
    # reformat counts df for subsequent groupby
    counts = sites.melt(id_vars=SITE_KEYS, value_vars=metadata['sample'],
                       var_name='sample', value_name='site_count').merge(metadata, on='sample')
    counts['gene_count'] = counts.groupby(['annot_gene_name', 'gene_ID', 'sample']).site_count.transform('sum')
    counts['usage_percent'] = 100 * (counts.site_count / counts.gene_count.replace(0, np.nan))
    # calculate the mean
    means = counts.groupby([*SITE_KEYS, 'condition'], sort=False, as_index=False).agg(
        mean_usage_percent=('usage_percent', 'mean'))
    return counts, means


def save_outputs(sites, metadata, genes, colors, outdir, window_bp):
    """Compute usage for all genes once and reuse it for individual panels."""
    grouped = group_ends(sites, metadata['sample'].tolist(), window_bp)
    counts, means = endpoint_usage(grouped, metadata)
    # Attach the condition mean to each sample row for the same endpoint and condition.
    data = counts.merge(means, on=[*SITE_KEYS, 'condition'], validate='many_to_one')
    data = data.rename(columns={'annot_gene_name': 'gene_name'})
    data['end_group_window_bp'] = window_bp

    tsv_options = dict(sep='\t', index=False, na_rep='NA')
    outdir.mkdir(parents=True, exist_ok=True)
    all_genes_tsv = outdir / 'all_genes.tsv'
    data.to_csv(all_genes_tsv, **tsv_options)
    print(all_genes_tsv)

    # Process each configured gene once, in configuration order, using the calculated results.
    for gene in dict.fromkeys(genes):
        gene_data = data.loc[data.gene_name.eq(gene)]
        gene_means = means.loc[means.annot_gene_name.eq(gene)]
        pdf = outdir / f'{gene}_panel.pdf'
        tsv = pdf.with_suffix('.tsv')
        plot_panel(gene, gene_data, gene_means, colors, pdf, window_bp)
        gene_data.to_csv(tsv, **tsv_options)
        print(pdf)
        print(tsv)


def plot_panel(gene, counts, means, colors, output, window_bp):
    """Draw exact or grouped endpoints with replicate dots and condition means."""
    # Pad the endpoint range by 6.5% on each side, with a minimum of 50 bp.
    positions = np.sort(counts.end_1based.unique())
    padding = max(np.ptp(positions) * .065, 50)
    limits = (positions[0] - padding, positions[-1] + padding)
    # Reverse the negative-strand axis so transcription runs from left to right.
    if counts.strand.iloc[0] == '-':
        limits = limits[::-1]

    # Use one row per condition with a shared usage scale.
    fig, axes = plt.subplots(len(colors), 1, squeeze=False, figsize=(6, 2 * len(colors)), sharey=True)
    label = 'exact ends' if window_bp == 1 else f'end groups (≤{window_bp} bp span)'
    axes[0, 0].set_title(f'{gene} · {len(positions)} {label}', pad=22)
    for ax, (condition, color) in zip(axes[:, 0], colors.items()):
        dots = counts.loc[counts.condition.eq(condition)]
        peaks = means.loc[means.condition.eq(condition)]
        # Draw each condition mean as a vertical stem with a horizontal cap.
        ax.vlines(peaks.end_1based, 0, peaks.mean_usage_percent, color=color)
        ax.scatter(peaks.end_1based, peaks.mean_usage_percent, marker='_', color=color, zorder=3)
        # Disable clipping so replicate markers at 0% usage remain fully visible.
        ax.scatter(dots.end_1based, dots.usage_percent, facecolors='white', edgecolors=color,
                   s=15, clip_on=False, zorder=2.6)
        # Report one total gene count per sample in replicate order.
        depths = dots.drop_duplicates('sample').sort_values('replicate', kind='stable').gene_count
        ax.annotate('Gene counts: ' + '/'.join(depths.astype(str)),
                    xy=(1, 1), xycoords='axes fraction', xytext=(0, 4),
                    textcoords='offset points', ha='right', va='bottom', fontsize=8)
        ax.set(xlim=limits, ylim=(0, 100), yticks=[0, 50, 100],
               ylabel=condition.replace('_', ' ') + '\nUsage (%)')
        ax.spines[['top', 'right']].set_visible(False)
        # Show endpoint marks and genomic coordinate labels only on the bottom panel.
        if ax is axes[-1, 0]:
            ax.plot(positions, np.zeros(len(positions)), '|', color='#647181', clip_on=False)
            ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
            ax.xaxis.set_major_locator(MaxNLocator(3))
            ax.set_xlabel(f'{counts.chrom.iloc[0]} genomic coordinate (1-based)')
        else:
            ax.tick_params(labelbottom=False)

    # Use one legend for all conditions; the markers describe the data, not the colors.
    fig.legend(handles=[Line2D([], [], marker='o', markerfacecolor='white', color='gray',
                              linestyle='none', label='Replicates'),
                        Line2D([], [], color='gray', marker='_', label='Mean usage')],
               loc='upper center', ncol=2)
    note = ('Exact transcript-model ends; no smoothing.' if window_bp == 1
            else 'Groups plotted at their lowest genomic coordinate.')
    fig.text(.02, .005, f'{note} Zero-depth samples are NA. No significance tests.', fontsize=9)
    fig.tight_layout(rect=(0, .025, 1, .95))
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, format='pdf', bbox_inches='tight')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=Path(__file__).resolve().with_name('config.yaml'))
    parser.add_argument('--abundance', type=Path, help='Override the TALON abundance TSV')
    parser.add_argument('--gtf', type=Path, help='Override the TALON GTF (plain or gzipped)')
    parser.add_argument('--sampletable', type=Path, help='Override the sample-to-condition TSV')
    parser.add_argument('--outdir', type=Path, help='Override the configured PDF and TSV directory')
    args = parser.parse_args()

    # load configs
    config_path = args.config.resolve()
    with config_path.open() as handle:
        config = yaml.safe_load(handle)
    root = config_path.parent
    abundance = args.abundance or root / config['abundance']
    gtf = args.gtf or root / config['gtf']
    sampletable = args.sampletable or root / config['sampletable']
    outdir = args.outdir or root / config['output_pdf']
    genes = config['gene']
    colors = config['condition_colors']
    window_bp = config.get('end_group_window_bp', 1)

    # validate plot settings
    if not isinstance(genes, list) or not genes or any(
        not isinstance(gene, str) or not gene.strip() or '/' in gene or '\\' in gene for gene in genes
    ):
        parser.error('Set gene to a non-empty list of gene names without path separators')
    if not colors:
        parser.error('Configure at least one condition in condition_colors')
    if type(window_bp) is not int or window_bp < 1:
        parser.error('end_group_window_bp must be a positive integer (1 keeps exact ends)')

    # load data
    try:
        metadata = load_sample_metadata(abundance, sampletable, colors)
        sites = load_counts(abundance, gtf, metadata, genes)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    # run calculations, plot and save TSVs
    save_outputs(sites, metadata, genes, colors, outdir, window_bp)


if __name__ == '__main__':
    main()
