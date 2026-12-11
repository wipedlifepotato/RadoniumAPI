# Biochemistry Module

This module provides a comprehensive framework for biochemical pathway analysis, including reaction balancing, pathway discovery, flux balance analysis, and advanced machine learning capabilities.

## Features

### Core Components

1. **Data Models** (`models.py`)
   - BiochemicalReaction, PathwayRecord, EnzymeRecord
   - Compound identification and provenance tracking
   - Evidence status and limitation handling

2. **Source Adapters** (`databases/`)
   - KEGGAdapter for KEGG pathway and compound data
   - RheaAdapter for biochemical reactions
   - UniProtAdapter for enzyme and protein data
   - ChEBIAdapter for chemical compound data

3. **Pathway Analysis** (`pathways.py`)
   - Curated pathway discovery from KEGG modules
   - Reaction ordering and direction analysis
   - Pathway direction and role determination

4. **Reaction Processing** (`reactions.py`)
   - Equation parsing and validation
   - Reaction enrichment with UniProt and Rhea data
   - KEGG/Rhea reaction comparison

5. **Structure Identification** (`structures.py`)
   - Compound identification by SMILES or name
   - InChIKey-based structure matching
   - Multi-source compound lookup

6. **Network Analysis** (`network.py`)
   - Metabolic network construction
   - Route finding and cycle detection
   - Dead-end analysis and gap detection

7. **Organism-Specific Networks** (`organism_network.py`, `organism_store.py`)
   - Organism-specific metabolic network building
   - Evidence tracking and association status
   - Network quality assessment

8. **Reaction Balancing** (`balance.py`)
   - Stoichiometric verification without prediction
   - Element and charge balancing
   - Formula and charge validation from curated sources

9. **Flux Balance Analysis** (`fba/`)
    - Mathematical modeling for FBA
    - Linear programming solver integration
    - Flux variability analysis (FVA)

### Enhanced Features

10. **Advanced Analysis** (`enhancements.py`)
    - Comprehensive pathway analysis with balance verification
    - Network optimization for efficiency, robustness, and coverage
    - Batch processing capabilities for large-scale analyses
    - Parallel execution for improved performance

11. **Network Analysis** (`network_analysis.py`)
    - Topological analysis with connectivity metrics
    - Centrality measures (degree, betweenness, closeness, eigenvector)
    - Robustness assessment and critical reaction identification
    - Community detection and network comparison

12. **Machine Learning** (`ml_prediction.py`)
    - Reaction feasibility prediction
    - Pathway function classification
    - Metabolic engineering target identification
    - Property prediction for biochemical reactions

13. **Enhanced Visualization** (`visualization_enhanced.py`)
    - Interactive pathway and network visualization
    - Multi-layer visualization with customizable layouts
    - Export to various formats (PNG, SVG, PDF, HTML)
    - Real-time dashboard creation

14. **Integration Framework** (`integration.py`)
    - Unified interface for all enhanced functionality
    - Session-based analysis management
    - Comprehensive reporting and recommendations
    - Batch processing and parallel execution

## Quick Start

### Basic Pathway Discovery

```python
from biochemistry.pathways import find_pathways
from biochemistry.structures import identify
from biochemistry.databases import ADAPTERS

# Identify a compound
compound = identify("glucose", ADAPTERS)

# Find pathways containing the compound
pathways, limitations = find_pathways(
    compound, 
    ADAPTERS, 
    max_pathways=5, 
    max_reactions=10
)

print(f"Found {len(pathways)} pathways")
```

### Reaction Balancing

```python
from biochemistry.balance import balance_reaction

# Balance a reaction
report = balance_reaction("C00001", ADAPTERS)  # H2O

print(f"Element balance: {report.element_status}")
print(f"Charge balance: {report.charge_status}")
print(f"Overall status: {report.status}")
```

### Network Analysis

```python
from biochemistry.network import build_network, find_routes
from biochemistry.pathways import find_pathways

# Build a network from pathways
compound = identify("glucose", ADAPTERS)
pathways, _ = find_pathways(compound, ADAPTERS, max_pathways=3)
network = build_network(pathways, ADAPTERS)

# Find routes between metabolites
routes = find_routes(
    network, 
    source="C00001",  # H2O
    target="C00031",  # Glucose
    max_length=5,
    max_routes=5
)

print(f"Found {len(routes.routes)} routes")
```

### Organism-Specific Analysis

```python
from biochemistry.organism_network import OrganismNetworkService
from biochemistry.databases import ADAPTERS

# Create service and build organism network
service = OrganismNetworkService(store)
build = service.build("hsa", ADAPTERS)  # Human

# Get network with filters
network = service.get_network(
    "hsa",
    ADAPTERS,
    evidence_level="EXPERIMENTALLY_CONFIRMED"
)

# Assess network quality
quality = service.quality("hsa")
print(f"Reaction count: {quality['reaction_count']}")
print(f"Association status: {quality['association_status_counts']}")
```

### Flux Balance Analysis

```python
from biochemistry.fba import FBARequest, FBAService

# Create FBA request
request = FBARequest(
    organism_id="hsa",
    objective={
        "direction": "maximize",
        "terms": [{"reaction_id": "R00001", "coefficient": 1.0}]
    }
)

# Run FBA
service = FBAService()
result = service.run(request)

print(f"Status: {result.status}")
print(f"Objective value: {result.objective_value}")
print(f"Solve time: {result.solve_time_seconds}s")
```

## Data Models

### Core Entities

- **BiochemicalReaction**: Represents a biochemical reaction with substrates, products, and enzymes
- **PathwayRecord**: Represents a curated metabolic pathway
- **EnzymeRecord**: Represents an enzyme with catalytic claims
- **IdentifiedCompound**: Represents a compound with structure identification

### Evidence and Provenance

- **EvidenceClaim**: Represents a biochemical claim with evidence status
- **Provenance**: Tracks the origin of each assertion
- **Limitations**: Documents known limitations and uncertainties

## Source Integration

### Supported Sources

1. **KEGG** (Kyoto Encyclopedia of Genes and Genomes)
   - Compounds, reactions, and pathways
   - Organism-specific pathway maps

2. **Rhea**
   - Biochemical reactions with stoichiometry
   - Cross-references to ChEBI compounds

3. **UniProt**
   - Enzyme and protein data
   - Catalytic claims and physiological directions

4. **ChEBI**
   - Chemical compound data
   - Formula and charge information

### Adapter Usage

```python
from biochemistry.databases import ADAPTERS

# Access KEGG data
kegg = ADAPTERS["KEGG"]
compound = kegg.get_compound("C00001")  # H2O
pathways = kegg.list_pathways("hsa")    # Human pathways

# Access UniProt data
uniprot = ADAPTERS["UniProt"]
enzymes = uniprot.search_by_ec("1.1.1.1")  # Alcohol dehydrogenase
```

## Best Practices

1. **Always check limitations**: Each result includes documented limitations
2. **Verify provenance**: Track the source of each assertion
3. **Handle incomplete data**: Use INSUFFICIENT_DATA status appropriately
4. **Respect curated data**: Never modify source equations or add missing data
5. **Use appropriate direction modes**: STRICT, REVERSIBLE, or UNKNOWN_DIRECTION

## Performance Considerations

1. **Caching**: Results are cached to avoid repeated API calls
2. **Batch operations**: Process multiple compounds or reactions together
3. **Network limits**: Set reasonable max_reactions limits for large networks
4. **Lazy loading**: Load data only when needed for specific analyses

## Contributing

When extending the module:

1. Follow existing patterns for data models and adapters
2. Document all limitations and uncertainties
3. Add appropriate provenance tracking
4. Include comprehensive tests
5. Update documentation with examples

## License

This module is part of the chem project and follows the same license terms.