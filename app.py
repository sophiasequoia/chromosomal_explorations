from dash import Dash, dcc, html, Input, Output, State, callback_context
import plotly.graph_objects as go
import pandas as pd
import numpy as np
# import json

# ============================================================
# CONFIGURATION
# ============================================================
DASH_H1 = 'Project Title' # <-- project title

META_PATH = 'path/to/metadata.csv' # <-- subject metadata path

# two sources of NGSadmix output .qopt files, for comparison of the two
SOURCE_1_NAME = '' # <-- str
SOURCE_1_QOPT_PATH_TEMPLATE = 'path/to/scaffold_{sc_num}_K{k}_admix.qopt' # <-- qopt files should mention number of K applied in NGSadmix run
SOURCE_1_K_OPTIONS = [] # list of int

SOURCE_2_NAME = '' # <-- str
SOURCE_2_QOPT_PATH_TEMPLATE = 'path/to/scaffold_{sc_num}_K{k}_admix.qopt' # <-- qopt files should mention number of K applied in NGSadmix run
SOURCE_2_K_OPTIONS = [] # list of int

# Using select (pure) individuals as anchors for cluster alignment across individual scaffold admix plots without CLUMPP/CLUMPAK
ANCHOR1 = [] # <-- list of identifiers from the metadata
ANCHOR2 = []
# ...

MAP_SYMB = '🐛' # <-- choose symbol for locating populations on the map

MAP_CITIES = pd.DataFrame({ # <-- lists of cities and lat/lon data to hardcode into the map (in lieu of using a dedicated python package for that function, which can of course be done instead)
    'name': [],
    'lat': [],
    'lon': []
})

# Color palettes
BG_COLOR = "#2b2d3e" # <-- choose background color
FONT_COLOR = '#e0e0e0' # <-- choose font color

SPECIES_COLOR_MAP = { # <-- choose colors for markers to identify which population is of which species according to metadata
    'species_1': 'pink',
    'species_2': 'steelblue',
    'species_3': '#90EE90',
    'species_4': '#F2683A'
    # ...
}

ADMIX_COLORS = ["steelblue", "#DDAA33", "pink", "green", "purple"] # <-- choose colors for admix clusters: count of colors must match max. K chosen above

# ============================================================

app = Dash(__name__)

# load data
meta_df = pd.read_csv(META_PATH, index_col=0)
meta_df.columns = meta_df.columns.str.lower()

# geo order
from scipy.spatial.distance import cdist

def nearest_neighbor_order(meta_df):
    pops_with_coords = meta_df.dropna(subset=['lat', 'lon']).groupby('population')[['lat', 'lon']].mean().reset_index()
    pops_without_coords = meta_df[meta_df['lat'].isna() | meta_df['lon'].isna()]['population'].unique().tolist()
    coords = pops_with_coords[['lat', 'lon']].values
    dist_matrix = cdist(coords, coords, metric='euclidean')
    n = len(pops_with_coords)
    visited = set()
    start = pops_with_coords['lon'].idxmin()
    order = [start]
    visited.add(start)
    for _ in range(n - 1):
        current = order[-1]
        distances = dist_matrix[current].copy()
        distances[list(visited)] = np.inf
        next_pop = np.argmin(distances)
        order.append(next_pop)
        visited.add(next_pop)
    ordered_pops = pops_with_coords.iloc[order]['population'].tolist()
    return ordered_pops + pops_without_coords

geo_order = nearest_neighbor_order(meta_df)
meta_df['geo_order'] = meta_df['population'].map({pop: i for i, pop in enumerate(geo_order)})

def align_qopt(admix_df, k):
    original_cols = [f'Cluster_{j+1}' for j in range(k)]
    col_anchor1 = admix_df[admix_df['name'] == ANCHOR1[0]][original_cols].idxmax(axis=1).values[0]
    col_anchor2 = admix_df[admix_df['name'] == ANCHOR2[0]][original_cols].idxmax(axis=1).values[0]
    remaining = [c for c in original_cols if c not in [col_anchor1, col_anchor2]]
    new_order = [col_anchor1, col_anchor2] + remaining
    rename_map = {new_order[i]: f'Cluster_{i+1}' for i in range(k)}
    return admix_df.rename(columns=rename_map)

def make_admix_plot(scaffold, k, sort_by, aligned, source, dedup=False, highlighted_names=None):
    sc_num = scaffold.split('_')[1]
    if source == SOURCE_2_NAME:
        k = 3
        q_path = SOURCE_2_QOPT_PATH_TEMPLATE.format(sc_num=sc_num)
    else:
        q_path = SOURCE_1_QOPT_PATH_TEMPLATE.format(sc_num=sc_num, k=k)

    try:
        q_df = pd.read_csv(q_path, sep=r'\s+', header=None)
    except FileNotFoundError:
        return go.Figure().update_layout(
                            title=f"No data found for source <{source}> at {q_path}", 
                            paper_bgcolor=BG_COLOR, 
                            plot_bgcolor=BG_COLOR, 
                            font=dict(color=FONT_COLOR)
                            )
    
    q_df.columns = [f'Cluster_{i+1}' for i in range(k)]
    admix_df = meta_df.join(q_df)

    if aligned:
        admix_df = align_qopt(admix_df, k)
    if dedup:
        admix_df = admix_df.drop_duplicates(subset='name', keep='first')

    df = admix_df.sort_values(sort_by).reset_index(drop=True)
    clusters = [f'Cluster_{i+1}' for i in range(k)]
    warning = f" | ⚠️ Clusters 3-{k} not aligned" if k >= 4 and aligned else ""

    # opacity based on highlighting
    if highlighted_names:
        opacities = [1.0 if name in highlighted_names else 0.15 for name in df['name'].values]
    else:
        opacities = [1.0] * len(df)

    fig = go.Figure()
    for i, cluster in enumerate(clusters):
        fig.add_trace(go.Bar(
            x=np.arange(len(df)),
            y=df[cluster].values,
            name=f"Cluster {i+1}",
            marker_color=ADMIX_COLORS[i],
            marker_opacity=opacities,
            customdata=np.stack([df['name'].values, df['species'].values, df['population'].values], axis=1),
            hovertemplate=(
                "<b>%{customdata[0]}</b><br>"
                "Species: %{customdata[1]}<br>"
                "Population: %{customdata[2]}<br>"
                "Proportion: %{y:.3f}<extra></extra>"
            )
        ))

    fig.update_layout(
        barmode="stack",
        title=f"Admixture | {scaffold} | K={k} | {source} | sorted by {sort_by}{warning}",
        paper_bgcolor=BG_COLOR, 
        plot_bgcolor=BG_COLOR, 
        font=dict(color=FONT_COLOR),
        xaxis=dict(tickmode="array", tickvals=np.arange(len(df)),
                   ticktext=df['name'].values, tickangle=-90, tickfont=dict(size=8)),
        height=350, template="plotly_white"
    )
    return fig

def make_map_plot(highlighted_names=None):
    df_map = meta_df.dropna(subset=['lat', 'lon'])
    df_map['marker_color'] = df_map['species'].map(SPECIES_COLOR_MAP)

    if highlighted_names:
        opacities = [0.8 if name in highlighted_names else 0.15 for name in df_map['name'].values]
        sizes = [24 if name in highlighted_names else 14 for name in df_map['name'].values]
    else:
        opacities = [0.4] * len(df_map)
        sizes = [20] * len(df_map)

    fig = go.Figure()

    fig.add_trace(go.Scattergeo(
        lon=df_map['lon'],
        lat=df_map['lat'],
        text=MAP_SYMB,
        customdata=df_map[['population', 'species', 'name']],
        mode='markers+text',
        marker=dict(size=sizes, color=df_map['marker_color'], opacity=opacities),
        textfont=dict(size=14, color=FONT_COLOR),
        hovertemplate='<b>%{customdata[2]}</b><br>%{customdata[0]}<br>%{customdata[1]}<extra></extra>',
        showlegend=False
    ))

    fig.add_trace(go.Scattergeo(
        lon=MAP_CITIES['lon'],
        lat=MAP_CITIES['lat'],
        text=MAP_CITIES['name'],
        mode='markers+text',
        textposition='top center',
        textfont=dict(color=BG_COLOR),
        marker=dict(size=6, color='gray', symbol='circle'),
        showlegend=False,
        hoverinfo='skip'
    ))

    # for species, color in SPECIES_COLOR_MAP.items():
    #     fig.add_trace(go.Scattergeo(
    #     lon=[None],
    #     lat=[None],
    #     mode='markers',
    #     marker=dict(size=10, color=color),
    #     name=species,
    #     showlegend=True
    # ))

    fig.update_layout(
        title='Termite collection sites',
        paper_bgcolor=BG_COLOR, 
        plot_bgcolor=BG_COLOR, 
        font=dict(color=FONT_COLOR),
        geo=dict(
            showland=True,
            landcolor='white',
            showocean=True,
            oceancolor='lightblue',
            showcoastlines=True,
            coastlinecolor='gray',
            center=dict(lat=42, lon=6),
            projection_scale=11
        ),
        height=500
    )
    return fig

# layout
app.layout = html.Div([
    html.H1(DASH_H1, style={'textAlign': 'center'}),

    # map
    dcc.Graph(id='map', figure=make_map_plot()),

    html.Hr(),

    # source 1 controls
    html.Div([
        html.H3(f"Admixture by {SOURCE_1_NAME}", style={'textAlign': 'left'}),
        html.Div([
            dcc.Dropdown(id=f'scaffold-{SOURCE_1_NAME[0].lower()}', options=[f'scaffold_{i}' for i in range(1, 22)], value='scaffold_1', style={'width': '200px', 'color': BG_COLOR}),
            dcc.Dropdown(id=f'k-{SOURCE_1_NAME[0].lower()}', options=SOURCE_1_K_OPTIONS, value=SOURCE_1_K_OPTIONS[1], style={'width': '100px', 'color': BG_COLOR}),
            dcc.Dropdown(id=f'sort-{SOURCE_1_NAME[0].lower()}', options=['name', 'geo_order'], value='name', style={'width': '150px', 'color': BG_COLOR}),
            dcc.Checklist(id=f'aligned-{SOURCE_1_NAME[0].lower()}', options=[{'label': 'Align', 'value': 'aligned'}], value=['aligned'], labelStyle={'color': FONT_COLOR}),
            dcc.Checklist(id=f'dedup-{SOURCE_1_NAME[0].lower()}', options=[{'label': 'Remove duplicates', 'value': 'dedup'}], value=[], labelStyle={'color': FONT_COLOR}),
        ], style={'display': 'flex', 'gap': '10px', 'alignItems': 'center'}),
        dcc.Graph(id=f'admix-{SOURCE_1_NAME[0].lower()}'),
    ]),

    html.Hr(),

    # source 2 controls
    html.Div([
        html.H3(f"Admixture by {SOURCE_2_NAME}", style={'textAlign': 'left'}),
        html.Div([
            dcc.Dropdown(id=f'scaffold-{SOURCE_2_NAME[0].lower()}', options=[f'scaffold_{i}' for i in range(1, 22)], value='scaffold_1', style={'width': '200px', 'color': BG_COLOR}),
            dcc.Dropdown(id=f'sort-{SOURCE_2_NAME[0].lower()}', options=['name', 'geo_order'], value='name', style={'width': '150px', 'color': BG_COLOR}),
            dcc.Dropdown(id=f'k-{SOURCE_2_NAME[0].lower()}', options=SOURCE_2_K_OPTIONS, value=SOURCE_2_K_OPTIONS[0], style={'width': '100px', 'color': BG_COLOR}),
            dcc.Checklist(id=f'aligned-{SOURCE_2_NAME[0].lower()}', options=[{'label': 'Align', 'value': 'aligned'}], value=['aligned'], labelStyle={'color': FONT_COLOR}),
            dcc.Checklist(id=f'dedup-{SOURCE_2_NAME[0].lower()}', options=[{'label': 'Remove duplicates', 'value': 'dedup'}], value=[], labelStyle={'color': FONT_COLOR}),
        ], style={'display': 'flex', 'gap': '10px', 'alignItems': 'center'}),
        dcc.Graph(id=f'admix-{SOURCE_2_NAME[0].lower()}'),
    ]),

    # hidden store for highlighted names
    dcc.Store(id='highlighted-names', data=[]),
], style={'backgroundColor': BG_COLOR, 'color': FONT_COLOR, 'minHeight': '100vh', 'padding': '20px'})

# callbacks
@app.callback(
    Output('highlighted-names', 'data'),
    Input('map', 'clickData'),
    Input(f'admix-{SOURCE_1_NAME[0].lower()}', 'clickData'),
    Input(f'admix-{SOURCE_2_NAME[0].lower()}', 'clickData'),
    State('highlighted-names', 'data')
)

def update_highlighted(map_click, admix_1_click, admix_2_click, current_highlighted):
    ctx = callback_context
    if not ctx.triggered:
        return []

    triggered_id = ctx.triggered[0]['prop_id'].split('.')[0]

    if triggered_id == 'map' and map_click:
        pop = map_click['points'][0]['customdata'][0]
        names = meta_df[meta_df['population'] == pop]['name'].tolist()
    elif triggered_id in [f'admix-{SOURCE_1_NAME[0].lower()}', f'admix-{SOURCE_2_NAME[0].lower()}']:
        click = admix_1_click if triggered_id == f'admix-{SOURCE_1_NAME[0].lower()}' else admix_2_click
        if not click:
            return current_highlighted or []
        pop = click['points'][0]['customdata'][2]
        names = meta_df[meta_df['population'] == pop]['name'].tolist()
    else:
        return []

    if set(names) == set(current_highlighted or []):
        return []
    return names

@app.callback(
    Output('map', 'figure'),
    Input('highlighted-names', 'data'),
)
def update_map(highlighted_names):
    return make_map_plot(highlighted_names if highlighted_names else None)

@app.callback(
    Output(f'admix-{SOURCE_1_NAME[0].lower()}', 'figure'),
    Input(f'scaffold-{SOURCE_1_NAME[0].lower()}', 'value'),
    Input(f'k-{SOURCE_1_NAME[0].lower()}', 'value'),
    Input(f'sort-{SOURCE_1_NAME[0].lower()}', 'value'),
    Input(f'aligned-{SOURCE_1_NAME[0].lower()}', 'value'),
    Input(f'dedup-{SOURCE_1_NAME[0].lower()}', 'value'),
    Input('highlighted-names', 'data'),
)
def update_admix_s(scaffold, k, sort_by, aligned, dedup, highlighted_names):
    return make_admix_plot(
        scaffold, k, sort_by,
        'aligned' in (aligned or []),
        SOURCE_1_NAME,
        'dedup' in (dedup or []),
        highlighted_names if highlighted_names else None
    )

@app.callback(
    Output(f'admix-{SOURCE_2_NAME[0].lower()}', 'figure'),
    Input(f'scaffold-{SOURCE_2_NAME[0].lower()}', 'value'),
    Input(f'sort-{SOURCE_2_NAME[0].lower()}', 'value'),
    Input(f'aligned-{SOURCE_2_NAME[0].lower()}', 'value'),
    Input(f'dedup-{SOURCE_2_NAME[0].lower()}', 'value'),
    Input(f'highlighted-names', 'data'),
)
def update_admix_m(scaffold, sort_by, aligned, dedup, highlighted_names):
    return make_admix_plot(
        scaffold, 3, sort_by,
        'aligned' in (aligned or []),
        SOURCE_2_NAME,
        'dedup' in (dedup or []),
        highlighted_names if highlighted_names else None
    )

if __name__ == '__main__':
    app.run(debug=True)