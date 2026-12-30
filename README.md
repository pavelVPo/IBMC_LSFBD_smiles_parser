# SMILES Parser

**The whole thing besides the symbols' classification (maybe) is in progress and will be modified substantially.** **update from 29.09.2026: symbols' classification is slightly reconsidered according to the current practical attempt to develop parser, and some other minor tweaks.**

For the SMILES (Simplified Molecular Input Line Entry System) reference, please, SEE:

-   <https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html>

-   <http://opensmiles.org/opensmiles.html>

-   <https://en.wikipedia.org/wiki/Simplified_Molecular_Input_Line_Entry_System>

In short:

-   SMILES is a language, which is used to describe a molecule in terms of and according to the rules of chemical valence and mathematical graph theory.

-   SMILES string is the linear notation of spanning tree of the graph representing molecule.

-   SMILES string includes atom symbols, bonds between them and some characteristics of these entities.

-   Also, according to the Wikipedia, "From the view point of a formal language theory, SMILES is a word. A SMILES is parsable with a context-free parser".

-   To build such a parser it will be useful to understand, what are the symbols and corresponding characters allowed in SMILES and what are their allowed combinations.

-   Also, according to the Wikipedia, "In terms of a graph-based computational procedure, SMILES is a string obtained by printing the symbol nodes encountered in a depth-first tree traversal of a chemical graph. The chemical graph is first trimmed to remove hydrogen atoms and cycles are broken to turn it into a spanning tree."

-   Thus, via direct left to right parsing of the SMILES, it is possible to obtain readily useful representation of the chemical structure.

## General SMILES parsing strategy

1.  Computer program accepts the SMILES string, i.e., sequence of characters constituting symbols having chemical meaning.

2.  Computer program process this string from left to right in chunks equal in length to the longest symbol possible in SMILES.

    **What is meant by "computer program process"?**

    | - Computer program has default state.
    | - Every time computer program encounters new (next) chunk and symbol, state of the computer program changes accordingly (taking into account program's current state and what symbol it encounters).
    | - At each step computer program takes some actions to produce an output.

3.  Computer program produces an output, i.e. graph representing chemical structure in such a way that this structure could be processed in computer further.

    **- - -**

    To get an insight into what kinds of state switching will be needed and possible for the program, it will be useful to check, which pairs of characters are possible in SMILES.

    | Topic of parsers is well developed, please, see the [Grune, D., & Jacobs, C. J. (2008). Introduction to parsing. In *Parsing techniques: A practical guide* (pp. 61-102). New York, NY: Springer New York.] and documentation and theory associated with the widely accepted parser generator software for the reference.

    To construct such a parser understanding of SMILES is needed, this understanding is about knowing symbols and characters, which could be present in the SMILES string; and rules of their arrangement. Thus, at the first stage all symbols and characters allowed in SMILES will be enumerated and classified.

    Probably the **main advantage** of such a straightforward strategy is the fact that it is quite simple to prove the correctness of its realization with regards to the whole SMILES string:

    1)  SMILES string is correctly parsed if all the the symbol pairs are parsed correctly under corresponding states.

    2)  As it can be seen from the analysis provided below, number of combinations of states and symbol pairs is countable and even moderate.

    **Thus**,

    1)  Correct parsing of all the theoretically possible pairs of SMILES symbols with the parser initialized with all the theoretically possible states will prove the general correctness of the parser.

    2)  Since the number of combinations of theoretically possible SMILES symbol pairs and states is moderate, such a prove is possible computationally, despite the fact that the number of all possible SMILES strings is huge.

## Enumeration and classification of the symbols and characters allowed in SMILES

The following types (upper level of classification) of SMILES symbols (sequence of characters having specific meaning) could be enumerated:

1.  **Atom** symbols including special ones
2.  **Square** bracket symbols
3.  **Bond** symbols including special one
4.  Bond **modifying** (multiplying) symbols
5.  **Cis/Trans** symbols
6.  All the symbols inside the square brackets besides the main atom symbol, i.e. **properties** (isotope symbols, chirality symbols, hydrogen symbols, charge symbols, atom class symbols)

Using faceted classification scheme (<https://en.wikipedia.org/wiki/Faceted_classification>) the following aspects meaningful for the parsing task could be used to describe symbols in SMILES further:

-   number of characters constituting the symbol

-   specific grammatical requirements (symbols of some atoms could only be valid when they are enclosed within the square brackets, symbols of other atoms do not require such enclosing)

-   aromaticity (for atoms only now and also for bonds in the earlier versions of SMILES, compatibility)

-   whether symbol marks the start or the end of something in case of symbols, which go in pairs (initiator (left), terminator (right))

-   whether symbol means the single additional bond (branch) or initiation / termination of the cycle (ring) - only for the bond multiplying symbols

-   whether symbol includes bonds explicitly or implicitly - only for the bond multiplying symbols

Using the information above, it is possible to

-   construct symbol classes using meaningful combinations of facets mentioned above

-   construct corresponding classes of characters providing some convenience for parsing -\> deprecated, now it seems that level of distinct characters is too much for the task of SMILES parsing

-   assess intersections and frequency of distinct symbols, types and classes in the available data, which will be useful while selecting particular parsing tactics

And then, select particular parsing approach and set of rules within it and set of technologies for implementation to hopefully finally come up with the pretty normal SMILES parser.

### Atom symbol type and corresponding symbol classes

#### What are they?

**Atom** symbol is the way to designate the node of the molecule's graph, i.e. an atom, in the SMILES string.

Atom symbols allowed in SMILES could be divided into two facets by their length:

-   symbols consisting of the single character

-   symbols consisting of two characters

Atom symbols allowed in SMILES could be divided into two facets by their grammatical requirements:

-   symbols, which could be written as is, corresponding atoms belong to the so called organic subset

-   symbols, which could be written only in the square brackets, so called bracket atoms and atoms from organic subset on condition that they have additional properties (charge, etc.)

Atom symbols allowed in SMILES could be divided into two categories depending on the nature of their bonding:

-   symbols of the aromatic atoms

-   symbols of the aliphatic atoms

Thus, the following classes of atom symbols allowed in SMILES could be enumerated and labeled:

1.  Single character atom symbols of organic (from so called *organic* subset) aromatic atoms lacking the additional grammatical requirements and features (**atom_oar**):

> b, c, n, o, s, p

2.  Single character atom symbols of organic aliphatic atoms lacking the additional grammatical requirements and features (**atom_oal**):

> B, C, N, O, S, P, F, I

3.  Single character atom symbols of aromatic atoms enclosed within brackets (**atom_bar**):

> b, c, n, o, s, p

4.  Single character atom symbols of bracket aliphatic atoms (**atom_bal**):

> H, B, C, N, O, F, P, S, K, V, Y, I, W, U

5.  Two character atom symbols of organic aliphatic atoms lacking the additional grammatical requirements and features (**atom_oal_2**):

> Cl, Br

6.  Two character atom symbols of in-bracket aromatic atoms (**atom_bar_2**):

> se, as, te

7.  Two character atom symbols of in-bracket aliphatic atoms (**atom_bal_2**):

> He, Li, Be, Ne, Na, Mg, Al, Si, Cl, Ar, Ca, Sc, Ti, Cr, Mn, Fe, Co, Ni, Cu, Zn, Ga, Ge, As, Se, Br, Kr, Rb, Sr, Zr, Nb, Mo, Tc, Ru, Rh, Pd, Ag, Cd, In, Sn, Sb, Te,Xe, Cs, Ba, Hf, Ta, Re, Os, Ir, Pt, Au, Hg, Tl, Pb, Bi, Po, At, Rn, Fr, Ra, Rf, Db, Sg, Bh, Hs, Mt, Ds, Rg, Cn, Fl, Lv, La, Ce, Pr, Nd, Pm, Sm, Eu, Gd, Tb, Dy, Ho, Er, Tm, Yb, Lu, Ac, Th, Pa, Np, Pu, Am, Cm, Bk, Cf, Es, Fm, Md, No, Lr

8.  Single character symbol of any atom or basically **anything**:

> \*

9.  Zero character (pseudo)symbol trailing start and end of the SMILES string (**ambient**)

> ""

### Square bracket symbol type and corresponding symbol classes

#### What are they?

**Square** bracket symbols **[, ]** is the SMILES way to mark the start of the record for an atom having some property (-ies) and is the way to designate the end for such a record.

10. Single character symbol to start the record for atom having property (-ies) (**s_square**)

> [

11. Single character symbol to end the record for atom having property (-ies) (**e_square**)

> ]

### Bond symbols and corresponding character classes

#### What are they?

**Bond** symbol is the way to designate the edge of the molecule's graph, i.e. chemical bond, in the SMILES string.

**There are six bond symbols allowed in SMILES, all of them are single character symbols and do not have other peculiar aspects, five of them correspond to the conventional type of chemical bond:**

12. Single character bond symbol corresponding to the single bond (**single_bond**):

> \-

13. Single character bond symbol corresponding to the double bond (**double_bond**):

> =

14. Single character bond symbol corresponding to the triple bond (**triple_bond**):

> \#

15. Single character symbol corresponding to the quadruple bond (**quadruple_bond**):

> \$

16. Single character symbol corresponding to the aromatic bond (**aromatic_bond**):

> :

It should be noted that this symbol (**:**) is deprecated and typically omitted. Aromaticity is rather described using atom symbols: **C** - aliphatic carbon, **c** - aromatic carbon; thus, bond between the **c** and **c** is considered aromatic without additional indications.

17. Single character symbol corresponding to the absence of the bond between the two specific atoms (**no_bond**):

> .

### Bond modifying (multiplying) symbols and corresponding characters

#### What are they?

Bond modifying (multiplying) symbols, i.e. **modifiers**, are used in SMILES to extend the number of atoms, for which connections to the current atom could be written using linear notation (SMILES).

Bond multiplying symbols allowed in SMILES could be divided into four facets by their length:

-   Single character symbols

-   Two-character symbols

-   Three-character symbols

-   Four-character symbols

Bond multiplying symbols allowed in SMILES go in pairs and thus could be divided into two facets according to their role in completing the task of the symbols pair:

-   Symbols initiators

-   Symbols terminators

Bond multiplying symbols allowed in SMILES could be divided into two facets by their task:

-   Symbols used to indicate simple additional bond for the current atom (branch)

-   Symbols used to indicate additional bond, which allows for the cycle (ring) to be formed

Bond multiplying symbols allowed in SMILES could be divided into two categories according to whether additional bond is explicitly written or assumed:

-   Symbols explicitly including additional bond (any bond could be added)

-   Symbols implicitly including additional bond (only single bond could be added)

##### Thus, the following classes of bond multiplying symbols could be found in SMILES:

18. Single character bond multiplying symbols initiators of branching with implicit bond (**bm_ibi**):

> (

19. Single character bond multiplying symbols initiators of rings with implicit bond (**bm_iri**):

> 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

20. Single character bond multiplying symbols terminators of branching with implicit bond (**bm_tbi**):

> )

21. Single character bond multiplying symbols terminators of rings with implicit bond (**bm_tri**):

> 0, 1, 2, 3, 4, 5, 6, 7, 8, 9

22. Two-character bond multiplying symbols initiators of branching with explicit bond (**bm_ibe_2**):

> ([-=#\$:.]

23. Two-character bond multiplying symbols initiators of rings with explicit bond (**bm_ire_2**):

> [-=#\$:.][0:9]

24. Three-character bond multiplying symbols initiators of rings with implicit bond (**bm_iri_3**):

> \%[0:9][1:9], %[1:9][0:9]

25. Four-character bond multiplying symbols initiators of rings with explicit bond (**bm_ire_4**):

> [-=#\$:.]%[0:9][1:9], [-=#\$:.]%[1:9][0:9]

26. Two-character bond multiplying symbols terminators of branching with explicit bond (**bm_tbe_2**):

> )[-=#\$:.]

27. Two-character bond multiplying symbols terminators of rings with explicit bond (**bm_tre_2**):

> [-=#\$:.][0:9]

28. Four-character bond multiplying symbols terminators of rings with explicit bond (**bm_tre_4**):

> [-=#\$:.]%[0:9][1:9], [-=#\$:.]%[1:9][0:9]

29. Three-character bond multiplying symbols terminators of rings with implicit bond (**bm_tri_3**):

> \%[0:9][1:9], %[1:9][0:9]

### Cis/Trans symbols and corresponding characters

#### What are they?

Cis/trans symbols is the way to designate the position of the nodes of the molecular graph, i.e. atoms, relative to the rotary non-permissive bond (=, #, \$).

Cis/trans symbols should always be paired, i.e. atoms on each side of the bond should have their own cis/trans symbol or such symbols should be omitted on each side of the bond. Thus, two facets of cis/trans symbols are allowed in SMILES:

30. Cis/trans single character symbols on the left side of the rotary non-permissive bond (**l_ct**):

> /, \\

31. Cis/trans symbols on the right side of the rotary non-permissive bond (**r_ct**):

> /, \\

Cis/trans symbols could be seen as bond modifiers, however, there is a rationale for them to constitute the distinct type: other mean to provide the spatial information is via atoms' properties, not bond modifying symbols. Thus, distinct type, to avoid confusion between the properties and modifiers.

Chemical logic behind these symbols is outstandingly well described in <http://opensmiles.org/opensmiles.html> including the fact that such combinations of these symbols as in F/C=C/F and C(\\F)=C/F are equivalent, since

> The "visual interpretation" of the "up-ness" or "down-ness" of each single bond is **relative to the carbon atom**, not the double bond, so the sense of the symbol changes when the fluorine atom moved from the left to the right side of the alkene carbon atom.

> *Note: This point was not well documented in earlier SMILES specifications, and several SMILES interpreters are known to interpret the `'/'` and `'\'` symbols incorrectly.**\****

> **\*** <http://opensmiles.org/opensmiles.html>

### All the symbols and corresponding character classes inside the square brackets besides the main atom symbol

#### What are they?

Symbols and corresponding characters inside the square brackets besides the main atom symbol (**properties**) describe the main bracket atom in terms of its mass number indicating specific isotope, chiral status, number of explicit hydrogens, charge and class assigned by the author of the particular SMILES string. It should be noted that any atom symbol could be found in the square brackets and any atom symbol should be put in the square brackets if corresponding atom has aforementioned properties.

These symbols will be categorized only by the length, this is sufficient for the purpose, since these symbols have the strict order of placement inside the brackets.

##### Isotope symbols

Isotope symbols are the symbols describing mass number of the specific atom.

Isotope symbols allowed in SMILES could be divided into 3 categories by their length:

32. Single character isotope symbols (**isotope**):

> 1, 2, 3, 4, 5, 6, 7, 8, 9

33. Multicharacter (from 2 to 3 characters) isotope symbols (**isotope_m**):

> [0:9][1:9], [1:9][0:9], [0:9][0:9][1:9], [0:9][1:9][0:9], [1:9][0:9][0:9]

##### Chirality symbols

Chirality symbols are used to show that an atom is a stereocenter.

Chirality symbols allowed in SMILES could be divided into 5 categories by their length:

34. Single character chirality symbol (**chiral**):

> \@

35. Two-character chirality symbol (**chiral_2**):

> \@, \@

36. Multicharacter (four or five character) chirality symbols (**chiral_m**):

> \@TH[1:2], \@AL[1:2], \@SP[1:3], \@TB[1:20], \@OH[1:30]

##### Hydrogen symbols

Hydrogen symbols are used to designate the number of explicit hydrogens of this atom.

Hydrogen symbols allowed in SMILES could be divided into 2 facets by their length:

37. Single character hydrogen symbol (**hydro**):

> H

38. Two-character hydrogen symbols (**hydro_2**):

> H[2:9]

##### Charge symbols

Charge symbols are used to describe the charge of this atom (**charge**).

Charge symbols allowed in SMILES could be divided into 2 facets by their length:

39. Single character charge symbols (**charge**):

> +, -

40. Two-character charge obsolete symbols (**charge_2**):

> ++, --

41. Multicharacter (two or three characters) charge symbols (**charge_m**):

> [+-][1:9], [+-]1[0:5]

##### Class symbols

Class symbols designate user-defined class of the atom.

Class symbols allowed in SMILES may have variable length, but there is no point to divide them into facets based on this aspect, so there is only:

42. Multicharacter (from 2 to 4 characters) atom class symbol type (**class**):

> :[0:9], :[0:9][0:9], :[0:9][0:9][0:9]

## Practical aspects of the proposed symbol classification

List of symbol belonging to the different types, classes and particular facets will be used during parsing and preliminary analysis.

Thus, simple and reliable procedure is needed to summarize all the information on classification and present it as a table for the further studies.

R language (<https://www.r-project.org/>) will be used to prepare such a table to start automating the further analysis early.

The table will consist of the following columns:

-   Record ID

-   Type of symbols

-   Class of symbols

-   Symbols

-   Short description of symbols' type

-   Short description of symbols' class

The results are given in the Table symbols.tsv, see prepareClassification\_\_Rcode.R for the details of realization.

### Intersections between the different types and classes of symbols

To apply proposed classification in practice the intersections between classes of symbols should be assessed, see Figure 1.

![**Figure 1.** Heatmap describing relations between the types and classes of symbols in SMILES language. White cells correspond to cases where classes are not intersected, pink cells are pairs of partially intersected classes, dark cells correspond to the classes described by identical sets of symbols.](hmap.png)

So, this heatmap visualizes the cases where additional checks of the current state are needed to assign correct symbol class. So, the state is needed for the successful parsing.

## State of the SMILES parser

At the moment the state variable of the parser seems to be reasonable to define via the following principal parameters (SEE **ps_supps.rs**, but the code itself is still the subject of changes), it is important to note that the state is given after the classification of the current symbol, preliminary assessment of the pair validity, but prior to the modification of the output (given that parser will effectively work further with the state and structure only), parameters will be recoded to numerics for the convinience:

1.  **status**, TRUE / FALSE, where TRUE is the absence of errors on the previous step and FALSE - error on the previous step.

    | 1,0

2.  **is_first**, TRUE - if current symbol is the first symbol, FALSE - otherwise.

    | 1,0

3.  **is_last**, TRUE - if current symbol is the last symbol, FALSE - otherwise.

    | 1,0

4.  **is_branch_open**, TRUE - if branch(es) is/are open (unpaired **bm_ib\*** symbol), FALSE - otherwise.

    | 1,0

5.  **is_ring_open**, TRUE - if ring(s) is/are open (unpaired **bm_ir\*** symbol), FALSE - otherwise.

    | 1,0

6.  **is_ct_open**, TRUE - if **l_ct** symbol still has not matching **r_ct** symbol at this point, FALSE - otherwise.

    | 1,0

7.  **pos_in_bracket**, position of the current symbol relative to the square brackets.

    | 0, 1, 2, 3, 4, 5, 6, 7, 8

    Where 0 - symbol is not in bracket; 1 - symbol is s_square; 2 - symbol is isotope at correct relative position; 3 - symbol is an atom at correct relative position; 4 - symbol is chirality symbol at correct relative position; 5 - symbol is hydro symbol at correct relative position; 6 - symbol is charge symbol at correct relative position; 7 - symbol is class symbol at correct relative position; 8 - symbol is e_square

8.  **pos_in_bracket\_\_prev**, position of the previous symbol relative to the square brackets.

    | 0, 1, 2, 3, 4, 5, 6, 7, 8

9.  **is_aromatic**, self-explanatory.

    | 0,1

10. **class**, class of the symbol; numerics could be deciphered using **symbols.tsv**.

    | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42

11. **class\_\_prev**, class of the previous symbol; numerics could be deciphered using **symbols.tsv**.

    | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42

So, all of the state variants should be enumerated and considered for the further parsing and it can be done using R:

```         
state_variants <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:1, 1:42, 1:42, 0:8)
```

This line gives the exact number of state variants, which should checked to verify the parser's correctness according to the introduction: only **18289152** variants should be checked and many of them are nonsensical according to the most basic SMILES rules and will be eliminated earlier (see the previous Readme versions and ps_supps.rs).

Still, it should be noted that this correctness is not about the rules of chemistry, it is only a guarantee that the parser will read exactly what is written on condition that the string does not violate the basic rules of the language and return an error otherwise.

## Forbidden variants of state

***WORK IN PROGRESS***

As it was written, some combinations of the state parameters are forbidden and could be eliminated prior to the main state check according to the more detailed parsing logic (see ps_supp.rs for the current state of realization), such variants will be listed here:

**Basics**

1.  All the states, where **status** is FALSE.

    1.  0

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  \*

    8.  \*

    9.  \*

    10. \*

    11. \*

    Because of the problem, which was detected on the previous step

    **Start**

2.  All the states, where **is_first** is TRUE and **class** is one of the following: 3, 4, 6, 7, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42

    1.  \*

    2.  1

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  \*

    8.  \*

    9.  \*

    10. [3, 4, 6, 7, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42]

    11. \*

    Since these classes could not be placed at the start of the SMILES string

    **End**

3.  All the states, where **is_last** is TRUE and **class** is one of the following: 3, 4, 6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 24, 25, 26, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42

    1.  \*

    2.  \*

    3.  1

    4.  \*

    5.  \*

    6.  \*

    7.  \*

    8.  \*

    9.  \*

    10. [3, 4, 6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 24, 25, 26, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42]

    11. \*

    Since these classes could not be placed at the end of the SMILES string

    **Position in brackets**

4.  All the states, where **pos_in_bracket** = 1 & (**pos_in_bracket\_\_prev** $\neq$ 0 \| **pos_in_bracket\_\_prev** $\neq$ 8)

    1.  \*

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  1

    8.  [1,2,3,4,5,6,7]

    9.  \*

    10. \*

    11. \*

    Since these classes could not be without the trailing closing square bracket

5.  All the states, where the order **in** brackets is wrong, in addition to the cases related to brackets, which were discussed earlier

    1.  \*

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  y $\leq$ x

    8.  x = sample of one from [1,2,3,4,5,6,7]

    9.  \*

    10. \*

    11. \*

    Since this in-bracket order is fixed

6.  All the states where in-bracket symbol besides opening bracket or closing bracket is preceded by the out-of-bracket symbol

    1.  \*

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  [2,3,4,5,6,7,8]

    8.  0

    9.  \*

    10. \*

    11. \*

    Since brackets should be open to put smth inside

7.  All the states where out-of-bracket symbols besides the closing bracket is preceded by the in-bracket symbol

    1.  \*

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  0

    8.  [1,2,34,5,6,7]

    9.  \*

    10. \*

    11. \*

    Since brackets should be closed to put smth outside

    **Forbidden pairs of symbol classes**

8.  All the states, where two bonds (also as a part of modifiers with explicit bonds) are going one after another

    1.  \*
    2.  \*
    3.  \*
    4.  \*
    5.  \*
    6.  \*
    7.  \*
    8.  \*
    9.  \*
    10. [12,13,14,15,16,17,23,25,27,28]
    11. [12,13,14,15,16,17,22,26]

    Since bonds should lead to an atom, not to the another bond

The code is provided below:

```         
### not for efficiency
symbs <- read.csv("C:/.../symbols.tsv", sep = "\t")
state_variants       <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1, 1:42, 1:42)
## Enumerate forbidden states, see the readme.md for the current list
state_forbid_one     <- expand.grid(0, 0:1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1, 1:42, 1:42)
state_forbid_two     <- expand.grid(0:1, 1, 0:1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1,
                                                c(3, 4, 6, 7, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42),
                                                    1:42)
state_forbid_three   <- expand.grid(0:1, 0:1, 1, 0:1, 0:1, 0:1, 0:8, 0:8, 0:1,
                                                    c(3, 4, 6, 7, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 22, 23, 24, 25, 26, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42),
                                                        1:42)
state_forbid_four    <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
                                                                    1,
                                                                    c(1,2,3,4,5,6,7),
                                                                    0:1, 1:42, 1:42)
state_forbid_five    <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
                                                                        c(1,2,3,4,5,6,7),
                                                                        c(1,2,3,4,5,6,7),
                                                                        0:1, 1:42, 1:42) |>
                                                 subset(Var7 <= Var8)
state_forbid_six       <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
                                                                    c(2,3,4,5,6,7,8),
                                                                    0,
                                                                    0:1, 1:42, 1:42)
state_forbid_seven   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1,
                                                                    0,
                                                                    c(1,2,3,4,5,6,7), 0:1, 1:42, 1:42)
state_forbid_eight   <- expand.grid(0:1, 0:1, 0:1, 0:1, 0:1, 0:1, c(0:8), c(0:8), 0:1,
                                                                    c(12,13,14,15,16,17,23,25,27,28),
                                                                    c(12,13,14,15,16,17,22,26))
                                 
# ...

## Convert dataframes to vectors of strings and exclude forbidden states
variants__vec      <-  state_variants     |> apply(1, paste0, collapse = "-")
forbid_one__vec    <-  state_forbid_one   |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_one__vec)
forbid_two__vec    <-  state_forbid_two   |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_two__vec)
forbid_three__vec  <-  state_forbid_three |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_three__vec)
forbid_four__vec   <-  state_forbid_four  |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_four__vec)
forbid_five__vec   <-  state_forbid_five  |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_five__vec)
forbid_six__vec    <-  state_forbid_six   |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_six__vec)
forbid_seven__vec  <-  state_forbid_seven |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_seven__vec)
forbid_eight__vec  <-  state_forbid_eight |> apply(1, paste0, collapse = "-")
variants__vec      <-  setdiff(variants__vec, forbid_eight__vec)
```

Subtraction of the forbidden states (**1-8** variants of state) is not exhaustive, but exhaustiveness is needed to select all the variants of state for further algorithm's verification. Thus, it will be reasonable to group remaining records according to the symbols' types and classes and express them in the human readable form to select the rest of forbidden variants, even if the proposed scheme will prevent their appearance during the actual parsing procedure.

## State of the SMILES parser, minimized

Also, it may be useful to try out even simpler, binary description of states for the sake of visualization:

1.  **status**, TRUE (1) / FALSE (0), where TRUE is the absence of errors on the previous step and FALSE - error on the previous step.

    | 1,0

2.  **is_first**, TRUE - if current symbol is the first symbol, FALSE - otherwise.

    | 1,0

3.  **is_last**, TRUE - if current symbol is the last symbol, FALSE - otherwise.

    | 1,0

4.  **is_branch_open**, TRUE - if branch(es) is/are open (unpaired **bm_ib\*** symbol), FALSE - otherwise.

    | 1,0

5.  **is_ring_open**, TRUE - if ring(s) is/are open (unpaired **bm_ir\*** symbol), FALSE - otherwise.

    | 1,0

6.  **is_ct_open**, TRUE - if **l_ct** symbol still has not matching **r_ct** symbol at this point, FALSE - otherwise.

    | 1,0

7.  **is_aromatic**, self-explanatory.

    | 0,1

8.  **status_next**, TRUE - current symbol is appropriate, FALSE - current symbol is inappropriate.

    | 0,1

## Forbidden variants of minimized state

1.  All the states, where **status** is FALSE.

    1.  0

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  \*

    8.  \*

2.  All the states, where **status_next** is FALSE.

    1.  \*

    2.  \*

    3.  \*

    4.  \*

    5.  \*

    6.  \*

    7.  \*

    8.  0

3.  Special cases, where **is_last** is TRUE and **is_ring_open** is TRUE and **status_next** is TRUE (impossible).

    1.  \*

    2.  \*

    3.  1

    4.  \*

    5.  1

    6.  \*

    7.  \*

    8.  1

4.  Special case, where **is_last** is TRUE and **is_ct_open** is TRUE and **status_next** is TRUE (impossible).

    1.  \*

    2.  \*

    3.  1

    4.  \*

    5.  \*

    6.  1

    7.  \*

    8.  1

5.  Special case, where **is_first** is TRUE and **is_branch_open** is TRUE and **status_next** is TRUE (impossible).

    1.  \*

    2.  \*

    3.  1

    4.  1

    5.  \*

    6.  \*

    7.  \*

    8.  1

6.  Special case, where **is_first** is TRUE and **is_ct_open** is TRUE and **status_next** is TRUE (impossible).

    1.  \*

    2.  1

    3.  \*

    4.  \*

    5.  \*

    6.  1

    7.  \*

    8.  1

7.  Special case, where **is_first** is TRUE and **is_last** is TRUE and **is_aromatic** is TRUE and **status_next** is TRUE (impossible).

    1.  \*

    2.  1

    3.  1

    4.  \*

    5.  \*

    6.  \*

    7.  1

    8.  1

Visualization of states is provided via **Figure 2**.

![**Figure 2.** UMAP plot depicting all possible states (minimized) of parser. Right panel includes variants for acceptable and erroneous structures; left panel includes errors of parsing. Blue points correspond to the acceptable variants, red points corepsond to erroneous SMILES strings, faded grey dots correspond to the probable errors of parser.](umap_status_plot.png)

**Figure 2.** UMAP plot depicting all possible states (minimized) of parser. Right panel includes variants for acceptable and erroneous structures; left panel includes errors of parsing. Blue points correspond to the acceptable variants, red points corepsond to erroneous SMILES strings, faded grey dots correspond to the probable errors of parser.

As it can be seen from **Figure 2** parser should be able to discriminate between multiple erroneous states and several acceptable, description of the errors should be quite handy for the users supplying chemical structures written as SMILES strings and for developer given the fact that some states correspond to the errors of parser.

