#include <assert.h>
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LEN(x) sizeof(x) / sizeof(x[0])

//==============================
//
//   Arena
//
//==============================

#define ARENA_CAPACITY 1024 * 1024 // 1 MB

typedef struct {
  char *base;
  size_t offset;   // In bytes
  size_t capacity; // In bytes
} Arena;

Arena arena_create(size_t size) {
  Arena a;
  a.base = malloc(size);
  if (a.base == NULL) {
    dprintf(2, "Malloc failed\n");
    exit(1);
  }
  a.offset = 0;
  a.capacity = size;
  return a;
}

void *arena_alloc(Arena *a, size_t size) {
  size_t aligned = (size + 7) & ~7;
  if (a->offset + aligned > a->capacity)
    return NULL;
  char *addr = a->base + a->offset;
  a->offset += aligned;
  return addr;
}

void arena_destroy(Arena *a) { free(a->base); }

//==============================
//
//   Molecule structures
//
//==============================

#define DEFAULT_BOND_ARRAY_SIZE 64
#define DEFAULT_ATOMS_ARRAY_SIZE 64

typedef struct {
  const char *name;
} Atom;

// This is a sparse incidence matrix entry
// Simple -> 1
// Double -> 2
// Triple -> 3
// ... and so on
typedef struct {
  size_t atom_a;
  size_t atom_b;
  unsigned short order;
} Bond;

typedef struct {
  const char *name;
  Atom **atoms;
  Bond *bonds;
  size_t atoms_count;
  size_t bonds_count;
} Molecule;

Atom *create_atom(Arena *a, const char *name) {
  Atom *atom = arena_alloc(a, sizeof(Atom));
  atom->name = name;
  return atom;
}

Molecule *create_molecule(Arena *a, const char *name) {
  Molecule *m = arena_alloc(a, sizeof(Molecule));
  m->name = name;
  m->bonds = arena_alloc(a, sizeof(Bond) * DEFAULT_BOND_ARRAY_SIZE);
  m->atoms = arena_alloc(a, sizeof(Atom *) * DEFAULT_ATOMS_ARRAY_SIZE);
  m->atoms_count = 0;
  m->bonds_count = 0;
  return m;
}

Molecule *clone_molecule(Arena *a, Molecule *original, const char *clone_name) {
  assert(original->atoms_count <= DEFAULT_ATOMS_ARRAY_SIZE);
  assert(original->bonds_count <= DEFAULT_BOND_ARRAY_SIZE);
  Molecule *new_molecule = create_molecule(a, clone_name);
  new_molecule->atoms_count = original->atoms_count;
  for (size_t a_idx = 0; a_idx < original->atoms_count; a_idx++) {
    // This is fine because all atoms have been preallocated at the
    // start of the program and only get freed after it ends. Atoms
    // are shared.
    new_molecule->atoms[a_idx] = original->atoms[a_idx];
  }
  new_molecule->bonds_count = original->bonds_count;
  for (size_t b_idx = 0; b_idx < original->bonds_count; b_idx++) {
    new_molecule->bonds[b_idx] = original->bonds[b_idx];
  }
  return new_molecule;
}

void push_atom(Molecule *m, Atom *atom) {
  assert(m->atoms_count < DEFAULT_ATOMS_ARRAY_SIZE);
  m->atoms[m->atoms_count++] = atom;
}
void push_bond(Molecule *m, size_t idx_a, size_t idx_b, unsigned short order) {
  assert(m->bonds_count < DEFAULT_BOND_ARRAY_SIZE);
  Bond bond;
  bond.order = order;
  bond.atom_a = idx_a;
  bond.atom_b = idx_b;
  m->bonds[m->bonds_count++] = bond;
}

//==============================
//
//   SMILES parsing
//
//==============================

typedef struct {
  Atom *H;
  Atom *C;
  Atom *O;
  Atom *N;
  Atom *P;
  Atom *S;
} AtomsPallette;

typedef enum {
  PARSER_STATE_START,
} SMILESParserState;

typedef struct {
  size_t base_index;
  size_t current_index;
} SmilesParser;

int char_is_atom(char atom) {
  switch (atom) {
  case 'C':
    return 1;
  case 'H':
    return 1;
  case 'O':
    return 1;
  case 'N':
    return 1;
  case 'P':
    return 1;
  case 'S':
    return 1;
  }
  return 0;
}

int char_bond_order(char c) {
  switch (c) {
  case '-':
    return 1;
  case '=':
    return 2;
  case '#':
    return 3;
  case '$':
    return 4;
  }
  return 0;
}

void push_atom_from_char(AtomsPallette *atoms, Molecule *m, char atom) {
  switch (atom) {
  case 'C':
    push_atom(m, atoms->C);
    break;
  case 'H':
    push_atom(m, atoms->H);
    break;
  case 'O':
    push_atom(m, atoms->O);
    break;
  case 'N':
    push_atom(m, atoms->N);
    break;
  case 'P':
    push_atom(m, atoms->P);
    break;
  case 'S':
    push_atom(m, atoms->S);
    break;
  }
}

#define STACK_SIZE 64
typedef struct {
  int data[STACK_SIZE];
  int top; // Index
} IndexStack;

void stack_push(IndexStack *stack, int item) {
  stack->data[stack->top++] = item;
}
int stack_peek(IndexStack *stack) { return stack->data[stack->top - 1]; }
int stack_pop(IndexStack *stack) { return stack->data[--stack->top]; }
size_t stack_size(IndexStack *stack) { return stack->top; }

Molecule *parse_smiles(Arena *a, AtomsPallette *atoms, const char *name,
                       const char *smiles) {
  Molecule *m = create_molecule(a, name);
  size_t len = strlen(smiles);
  IndexStack branch_stack = {0};
  int ring_openings[10];
  memset(ring_openings, -1, sizeof(ring_openings));

  unsigned short next_bond_order = 1;
  int last_atom_idx = -1; // -1 means no atom pushed yet

  for (size_t i = 0; i < len; i++) {
    if (smiles[i] == '(') {
      stack_push(&branch_stack, last_atom_idx);
      continue;
    }
    if (smiles[i] == ')') {
      last_atom_idx = stack_pop(&branch_stack);
    }
    int bond_order = char_bond_order(smiles[i]);
    if (bond_order > 0) {
      next_bond_order = bond_order;
      continue;
    }
    if (char_is_atom(smiles[i])) {
      size_t current_idx = m->atoms_count;
      push_atom_from_char(atoms, m, smiles[i]);
      if (last_atom_idx >= 0) {
        push_bond(m, last_atom_idx, current_idx, next_bond_order);
        next_bond_order = 1; // reset
      }
      last_atom_idx = current_idx;
    }
    if (isdigit(smiles[i])) {
      int ring_idx = atoi(&smiles[i]) - 1;
      if (ring_openings[ring_idx] > -1) {
        push_bond(m, last_atom_idx, ring_openings[ring_idx], next_bond_order);
        ring_openings[ring_idx] = -1;
        continue;
      }
      ring_openings[ring_idx] = last_atom_idx;
      continue;
    }
  }
  return m;
}

size_t get_atoms_count(Molecule *m, Atom *atom) {
  size_t count = 0;
  for (size_t i = 0; i < m->atoms_count; i++) {
    if (m->atoms[i] == atom)
      count++;
  }
  return count;
}

void print_molecule(Molecule *m) {
  printf("Molecule: %s\n", m->name);
  printf("  Formula: ");
  // Print each unique atom type with its count
  // Since palette is small, just check each manually
  const char *elements[] = {"C", "O", "H", "N", "P", "S"};
  for (size_t e = 0; e < 5; e++) {
    size_t count = 0;
    for (size_t i = 0; i < m->atoms_count; i++) {
      if (strcmp(m->atoms[i]->name, elements[e]) == 0)
        count++;
    }
    if (count == 1)
      printf("%s", elements[e]);
    else if (count > 1)
      printf("%s%zu", elements[e], count);
  }
  printf("\n  Bonds: ");
  for (size_t i = 0; i < m->bonds_count; i++) {
    Bond *b = &m->bonds[i];
    const char *bond_str = b->order == 2 ? "=" : b->order == 3 ? "#" : "-";
    printf("%s%s%s ", m->atoms[b->atom_a]->name, bond_str,
           m->atoms[b->atom_b]->name);
  }
  printf("\n");
}

//==============================
//
//   Pattern matching
//
//==============================

// For now let's assume that every transform step
// changes the order of a bond. Maybe extend this later
// if necessary. Change this into a tagged union?
typedef struct {
  size_t bond_index;
  int new_order;
} TransformStep;

#define MAX_TRANSFORM_STEPS 16
typedef struct {
  const char *name;
  Molecule *pattern;
  TransformStep steps[MAX_TRANSFORM_STEPS];
  size_t steps_count;
} Transform;

#define MAX_PATTERN_SIZE 128
typedef struct {
  int pattern_atom_to_target[MAX_PATTERN_SIZE];
  int pattern_bond_to_target[MAX_PATTERN_SIZE];
} MatchMap;

int match_subgraph_from(Molecule *target, Molecule *pattern, MatchMap *match,
                        size_t p_idx, size_t t_idx) {
  if (target->atoms[t_idx] != pattern->atoms[p_idx])
    return 0;
  for (size_t pb_idx = 0; pb_idx < pattern->bonds_count; pb_idx++) {
    Bond pattern_bond = pattern->bonds[pb_idx];
    Atom *pattern_bond_a = pattern->atoms[pattern_bond.atom_a];
    Atom *pattern_bond_b = pattern->atoms[pattern_bond.atom_b];
    int found = 0;
    for (size_t tb_idx = 0; tb_idx < target->bonds_count; tb_idx++) {
      Bond target_bond = target->bonds[tb_idx];
      Atom *target_bond_a = target->atoms[target_bond.atom_a];
      Atom *target_bond_b = target->atoms[target_bond.atom_b];

      if (target_bond.order != pattern_bond.order)
        continue;

      if (target_bond_a == pattern_bond_a && target_bond_b == pattern_bond_b) {
        found = 1;
        match->pattern_bond_to_target[pb_idx] = tb_idx;
        match->pattern_atom_to_target[pattern_bond.atom_a] = target_bond.atom_a;
        match->pattern_atom_to_target[pattern_bond.atom_b] = target_bond.atom_b;
        break;
      }
      if (target_bond_a == pattern_bond_b && target_bond_b == pattern_bond_a) {
        found = 1;
        match->pattern_bond_to_target[pb_idx] = tb_idx;
        match->pattern_atom_to_target[pattern_bond.atom_a] = target_bond.atom_b;
        match->pattern_atom_to_target[pattern_bond.atom_b] = target_bond.atom_a;
        break;
      }
    }
    if (!found)
      return 0;
  }
  return 1;
}

int match_subgraph(Molecule *target, Molecule *pattern, MatchMap *out_match) {
  for (size_t t_idx = 0; t_idx < target->atoms_count; t_idx++) {
    for (size_t i = 0; i < MAX_PATTERN_SIZE; i++) {
      out_match->pattern_atom_to_target[i] = -1;
      out_match->pattern_bond_to_target[i] = -1;
    }
    if (match_subgraph_from(target, pattern, out_match, 0, t_idx)) {
      return 1;
    }
  }
  return 0;
}

//==============================
//
//   Pathway
//
//==============================

#define MAX_NUM_FRAGMENTS 16
typedef struct PathwayNode {
  Molecule *precursor;
  Transform *transform;
  struct PathwayNode *children[MAX_NUM_FRAGMENTS];
  size_t children_count;
} PathwayNode;

PathwayNode *pathway_node_create(Arena *a, Molecule *m) {
  PathwayNode *node = arena_alloc(a, sizeof(PathwayNode));
  node->precursor = m;
  node->children_count = 0;
  return node;
}

int find_molecule_ccs_dfs(Molecule *m, int *ccs, size_t *num_ccs,
                          size_t start) {
  assert(m->atoms_count <= DEFAULT_ATOMS_ARRAY_SIZE);
  if (ccs[start] >= 0)
    return 0;
  ccs[start] = *num_ccs;
  for (size_t b_idx = 0; b_idx < m->bonds_count; b_idx++) {
    Bond b = m->bonds[b_idx];
    if (b.order == 0)
      continue;
    if (start == b.atom_b) {
      find_molecule_ccs_dfs(m, ccs, num_ccs, b.atom_a);
    }
    if (start == b.atom_a) {
      find_molecule_ccs_dfs(m, ccs, num_ccs, b.atom_b);
    }
  }
  return 1;
}

void split_molecule_ccs(Arena *a, PathwayNode *node, Molecule *m, int *ccs,
                        int num_ccs) {
  // Split the molecule based on the ccs

  int old_to_new_index[DEFAULT_ATOMS_ARRAY_SIZE];

  for (size_t cc_idx = 0; cc_idx < num_ccs; cc_idx++) {
    char *buf = arena_alloc(a, 256);
    sprintf(buf, "%s:%zu", m->name, cc_idx);
    Molecule *child = create_molecule(a, buf);

    size_t new_index = 0;
    for (size_t a_idx = 0; a_idx < m->atoms_count; a_idx++) {
      if (ccs[a_idx] != cc_idx)
        continue;
      child->atoms[child->atoms_count++] = m->atoms[a_idx];
      old_to_new_index[a_idx] = new_index++;
    }

    for (size_t b_idx = 0; b_idx < m->bonds_count; b_idx++) {
      Bond b = m->bonds[b_idx];
      if (ccs[b.atom_b] != cc_idx || ccs[b.atom_a] != cc_idx)
        continue;
      Bond new_bond = b;
      new_bond.atom_a = old_to_new_index[b.atom_a];
      new_bond.atom_b = old_to_new_index[b.atom_b];
      child->bonds[child->bonds_count++] = new_bond;
    }
    PathwayNode *child_node = pathway_node_create(a, child);
    node->children[node->children_count++] = child_node;
  }
}

void apply_transform_step(Arena *a, Molecule *precursor, TransformStep *step,
                          MatchMap *matches) {
  size_t bond_index = step->bond_index;
  int new_order = step->new_order;
  precursor->bonds[matches->pattern_bond_to_target[bond_index]].order =
      new_order;
}
void apply_transform(Arena *a, PathwayNode *node, Transform *transform,
                     MatchMap *matches) {
  Molecule *precursor = node->precursor;
  node->transform = transform;

  Molecule *temp_clone = clone_molecule(a, precursor, precursor->name);
  for (size_t i = 0; i < transform->steps_count; i++) {
    TransformStep step = transform->steps[i];
    apply_transform_step(a, temp_clone, &step, matches);
  }

  int ccs[DEFAULT_ATOMS_ARRAY_SIZE];
  memset(ccs, -1, DEFAULT_ATOMS_ARRAY_SIZE * sizeof(int));
  size_t num_ccs = 0;

  for (size_t a_idx = 0; a_idx < temp_clone->atoms_count; a_idx++) {
    if (find_molecule_ccs_dfs(temp_clone, ccs, &num_ccs, a_idx)) {
      num_ccs++;
    }
  }

  split_molecule_ccs(a, node, temp_clone, ccs, num_ccs);
}

void expand_node(Arena *a, AtomsPallette *atoms, PathwayNode *node,
                 Transform *transforms, size_t transforms_count, size_t depth) {
  if (depth == 0)
    return;

  for (size_t i = 0; i < transforms_count; i++) {
    MatchMap matches = {0};
    memset(matches.pattern_atom_to_target, -1,
           sizeof(matches.pattern_atom_to_target));
    memset(matches.pattern_bond_to_target, -1,
           sizeof(matches.pattern_bond_to_target));
    int matched =
        match_subgraph(node->precursor, transforms[i].pattern, &matches);
    if (!matched)
      continue;
    apply_transform(a, node, &transforms[i], &matches);
    printf("Matched: %s\n", transforms[i].name);
  }

  for (size_t child_idx = 0; child_idx < node->children_count; child_idx++) {
    expand_node(a, atoms, node->children[child_idx], transforms,
                transforms_count, depth - 1);
  }
}

void print_pathway(PathwayNode *root, size_t level) {
  if (root->transform) {
    printf("[%zu]: %s\n", level, root->transform->name);
  } else {
    printf("[%zu]\n", level);
  }
  print_molecule(root->precursor);
  for (size_t i = 0; i < root->children_count; i++) {
    print_pathway(root->children[i], level + 1);
  }
}

//==============================
//
//   Main
//
//==============================

int main() {
  Arena a = arena_create(ARENA_CAPACITY);

  // Common atoms

  Atom *H = create_atom(&a, "H");
  Atom *C = create_atom(&a, "C");
  Atom *O = create_atom(&a, "O");
  Atom *N = create_atom(&a, "N");
  Atom *P = create_atom(&a, "P");
  Atom *S = create_atom(&a, "S");

  AtomsPallette atoms = {
      .H = H,
      .C = C,
      .O = O,
      .N = N,
      .P = P,
      .S = S,
  };

  // Define transforms here

  Transform transforms[] = {
      {.name = "ester bond break",
       .pattern = parse_smiles(&a, &atoms, "ester", "C(=O)O"),
       .steps = {{.bond_index = 1, .new_order = 0}},
       .steps_count = 1}};

  // We're in principle going to ignore hydrogens, assuming these will take up
  // the missing spots in our molecules. Let's see how this goes.
  // By this logic, ethane would be simply C-C

  Molecule *ethane = parse_smiles(&a, &atoms, "ethane", "CC");     // Ethane
  Molecule *ethanal = parse_smiles(&a, &atoms, "ethanal", "C=O");  // Ethanal
  Molecule *methanol = parse_smiles(&a, &atoms, "methanol", "CO"); // Methanol
  Molecule *ethanol = parse_smiles(&a, &atoms, "ethanol", "CCO");  // Ethanol
  Molecule *isopropanol =
      parse_smiles(&a, &atoms, "isopropanol", "C(CO)C"); // isopropanol
                                                         // Simple alkanes
  Molecule *propane = parse_smiles(&a, &atoms, "propane", "CCC");
  Molecule *isobutane = parse_smiles(&a, &atoms, "isobutane", "CC(C)C");
  Molecule *neopentane = parse_smiles(&a, &atoms, "neopentane", "CC(C)(C)C");

  // Functional groups
  Molecule *acetone = parse_smiles(&a, &atoms, "acetone", "CC(=O)C");
  Molecule *acetic_acid = parse_smiles(&a, &atoms, "acetic_acid", "CC(=O)O");
  Molecule *methylamine = parse_smiles(&a, &atoms, "methylamine", "CN");
  Molecule *dimethylether = parse_smiles(&a, &atoms, "dimethylether", "COC");

  // A bit more complex
  Molecule *alanine = parse_smiles(&a, &atoms, "alanine", "CC(N)C(=O)O");

  // Cycles
  Molecule *cyclohexane = parse_smiles(&a, &atoms, "cyclohexane", "C1CCCCC1");
  Molecule *benzene = parse_smiles(&a, &atoms, "benzene", "C1=CC=CC=C1");

  Molecule *ethyl_acetate =
      parse_smiles(&a, &atoms, "ethyl_acetate", "CC(=O)OCC(=O)CC");

  PathwayNode *root = pathway_node_create(&a, ethyl_acetate);
  expand_node(&a, &atoms, root, transforms, LEN(transforms), 3);

  print_pathway(root, 0);

  arena_destroy(&a);
  return 0;
}
