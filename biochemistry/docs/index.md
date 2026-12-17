# Biochemistry Module Documentation

## Overview

The biochemistry module provides a comprehensive framework for biochemical pathway analysis, including reaction balancing, pathway discovery, and flux balance analysis. The module is designed to work with curated biochemical databases and provides tools for metabolic network construction and analysis.

## Architecture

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

9. **Visualization** (`visualization.py`)
   - SVG pathway rendering
   - Network visualization with stable IDs
   - Interactive node and edge support

10. **Flux Balance Analysis** (`fba/`)
    - Mathematical modeling for FBA
    - Linear programming solver integration
    - Flux variability analysis (FVA)

## Quick Start

### Installation

```bash
pip install -r requirements.txt
```

### Basic Usage

```python
from biochemistry.structures import identify
from biochemistry.pathways import find_pathways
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
pathways, _ = find_pathways(compound, ADAPTERS, max_pathways=3, max_reactions=10)
network = build_network(pathways, ADAPTERS, max_reactions=15)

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

## Detailed Documentation

### Data Models

#### Core Entities

- **BiochemicalReaction**: Represents a biochemical reaction with substrates, products, and enzymes
- **PathwayRecord**: Represents a curated metabolic pathway
- **EnzymeRecord**: Represents an enzyme with catalytic claims
- **IdentifiedCompound**: Represents a compound with structure identification

#### Evidence and Provenance

- **EvidenceClaim**: Represents a biochemical claim with evidence status
- **Provenance**: Tracks the origin of each assertion
- **Limitations**: Documents known limitations and uncertainties

### Source Integration

#### Supported Sources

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

#### Adapter Usage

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

### Pathway Analysis

#### Pathway Discovery

```python
from biochemistry.pathways import find_pathways

# Find pathways containing a compound
pathways, limitations = find_pathways(
    compound, 
    ADAPTERS, 
    max_pathways=10,
    max_reactions=20
)
```

#### Pathway Direction Analysis

```python
from biochemistry.pathways import pathway_direction

# Determine physiological direction of a pathway
direction = pathway_direction(pathway, ADAPTERS)
```

#### Pathway Reachability

```python
from biochemistry.pathways import pathway_reachable

# Check if a metabolite is reachable in a pathway
is_reachable = pathway_reachable(
    pathway,
    metabolite_id,
    ADAPTERS,
    max_depth=5
)
```

### Network Analysis

#### Network Construction

```python
from biochemistry.network import build_network

# Build network from pathways
network = build_network(
    pathways,
    ADAPTERS,
    max_reactions=100,
    currency_metabolites=frozenset(["C00001", "C00002", "C00008"])
)
```

#### Route Finding

```python
from biochemistry.network import find_routes

# Find routes between metabolites
routes = find_routes(
    network,
    source="C00001",
    target="C00031",
    max_length=10,
    max_routes=5
)
```

#### Cycle Detection

```python
from biochemistry.network import find_cycles

# Find cycles in the network
cycles, truncated = find_cycles(
    network,
    max_cycles=10
)
```

### Reaction Balancing

#### Basic Balancing

```python
from biochemistry.balance import balance_reaction

# Balance a reaction
report = balance_reaction(reaction_id, ADAPTERS)
```

#### Balance Report Analysis

```python
# Check balance status
if report.status == BalanceStatus.BALANCED:
    print("Reaction is balanced")
elif report.status == BalanceStatus.UNBALANCED:
    print("Reaction is unbalanced")
    print(f"Element balance: {report.element_balance}")
elif report.status == BalanceStatus.INSUFFICIENT_DATA:
    print("Insufficient data for balancing")
```

### Organism-Specific Analysis

#### Network Building

```python
from biochemistry.organism_network import OrganismNetworkService

# Create service
service = OrganismNetworkService(store)

# Build organism network
build = service.build(
    "hsa",  # Human
    ADAPTERS,
    max_pathways=50,
    max_genes_per_pathway=200,
    max_reactions=500
)
```

#### Network Retrieval

```python
# Get network with filters
network = service.get_network(
    "hsa",
    ADAPTERS,
    evidence_level="EXPERIMENTALLY_CONFIRMED",
    limit=100
)
```

#### Quality Assessment

```python
# Assess network quality
quality = service.quality("hsa")
print(f"Reaction count: {quality['reaction_count']}")
print(f"Association status counts: {quality['association_status_counts']}")
```

### Flux Balance Analysis

#### Model Building

```python
from biochemistry.fba import FBAModel, FBAMetabolite, FBAReaction

# Create metabolites
metabolites = [
    FBAMetabolite(id="M1", name="Metabolite 1"),
    FBAMetabolite(id="M2", name="Metabolite 2")
]

# Create reactions
reactions = [
    FBAReaction(
        id="R1",
        name="Reaction 1",
        metabolites={"M1": -1.0, "M2": 1.0},
        lower_bound=0.0,
        upper_bound=10.0
    )
]

# Create model
model = FBAModel(
    organism_id="hsa",
    metabolites=metabolites,
    reactions=reactions
)
```

#### Optimization

```python
from biochemistry.fba import FBARequest, FBAService

# Create optimization request
request = FBARequest(
    organism_id="hsa",
    objective={
        "direction": "maximize",
        "terms": [{"reaction_id": "R1", "coefficient": 1.0}]
    }
)

# Run optimization
service = FBAService()
result = service.run(request)
```

#### Flux Variability Analysis

```python
# Run FVA
fva_result = service.run_fva(model)
```

## Best Practices

### General Guidelines

1. **Always check limitations**: Each result includes documented limitations
2. **Verify provenance**: Track the source of each assertion
3. **Handle incomplete data**: Use INSUFFICIENT_DATA status appropriately
4. **Respect curated data**: Never modify source equations or add missing data
5. **Use appropriate direction modes**: STRICT, REVERSIBLE, or UNKNOWN_DIRECTION

### Performance Considerations

1. **Caching**: Results are cached to avoid repeated API calls
2. **Batch operations**: Process multiple compounds or reactions together
3. **Network limits**: Set reasonable max_reactions limits for large networks
4. **Lazy loading**: Load data only when needed for specific analyses

### Error Handling

1. **Source availability**: Check if sources are available before making requests
2. **Circuit breakers**: The module implements circuit breakers for API failures
3. **Graceful degradation**: Handle missing data appropriately
4. **Validation**: Always validate models before running analyses

## Testing

### Running Tests

```bash
# Run all tests
python biochemistry/tests/run_tests.py

# Run unit tests only
python biochemistry/tests/run_tests.py --type unit

# Run integration tests only
python biochemistry/tests/run_tests.py --type integration

# Run tests with coverage
python biochemistry/tests/run_tests.py --coverage
```

### Test Categories

1. **Unit Tests**: Test individual components in isolation
2. **Integration Tests**: Test component interactions
3. **Model Tests**: Test data models and validation
4. **Adapter Tests**: Test database adapter functionality
5. **Analysis Tests**: Test pathway and network analysis
6. **FBA Tests**: Test flux balance analysis

## Contributing

### Development Setup

1. Fork the repository
2. Create a feature branch
3. Make your changes
4. Add tests for new functionality
5. Run the test suite
6. Submit a pull request

### Code Style

- Follow PEP 8 style guidelines
- Use type hints for all function signatures
- Document all public functions and classes
- Write comprehensive docstrings

### Testing Requirements

- All new functionality must include tests
- Tests should cover both success and error cases
- Integration tests should verify component interactions
- Test coverage should be maintained above 80%

## License

This module is part of the chem project and follows the same license terms.