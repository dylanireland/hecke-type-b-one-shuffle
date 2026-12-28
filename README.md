# The spectrum of the 1-shuffle element in the Hecke algebra of type B

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10446](https://hexagonmath.org/2612.10446).

In 2017 O. Ogievetsky and V. Petrova conjectured a formula for the eigenvalues of a certain element of an
algebra, which comes from a card shuffle [1]. The paper in this repository, [paper.tex](paper.tex), proves the
formula and shows how often each eigenvalue occurs.

## The shuffle

The cards of a deck can lie face up or face down. One step of the shuffle takes the last card, turns it over or
leaves it as it is, and puts it back at any place in the deck. With n cards there are 2n possible moves.

What the shuffle does to a deck in the long run depends on its eigenvalues, a short list of numbers. For this
shuffle they are 0, 2, 4, ..., 2n. (If every move has the same chance, divide them by 2n.) The number 2l occurs
as often as there are arrangements of the deck with exactly l cards in their own place and face up. For three
cards there are 48 arrangements:

| cards in their own place and face up | arrangements | eigenvalue |
| --- | --- | --- |
| 0 | 29 | 0 |
| 1 | 15 | 2 |
| 2 | 3 | 4 |
| 3 | 1 | 6 |

All this was known.

## The question

The moves of the cards generate an algebra. It has a well known deformation with two parameters p and q, the
Hecke algebra of type B, and for p = q = 1 this is the algebra of the cards. Ogievetsky and Petrova found the
element of the deformed algebra that takes the place of the shuffle. They computed its eigenvalues for small n
and conjectured that for every n they are the numbers

    (p^2 + q^(2(j-l))) (1 + q^2 + q^4 + ... + q^(2l-2))

for all whole numbers j and l with 0 <= l <= j <= n, except j = n-1.

## The answer

This is true for every n and for all p and q other than 0. The paper also shows how often each number occurs. The
pair (j, l) belongs to the arrangements of the deck with exactly j cards in their own place, l of them face up,
and it occurs once for each of them. So the parameters also notice the cards that are in their own place but face
down. For three cards, with P = p^2 and Q = q^2:

| pairs (j, l) | eigenvalue | how often |
| --- | --- | --- |
| (0,0), (1,0), (3,0) | 0 | 16 + 12 + 1 |
| (1,1) | P + 1 | 12 |
| (3,1) | P + Q^2 | 3 |
| (3,2) | (P + Q)(1 + Q) | 3 |
| (3,3) | (P + 1)(1 + Q + Q^2) | 1 |

The 15 arrangements with exactly one card in place and face up are of two kinds. In 12 of them the two other cards
have changed places, and in 3 of them they are in their own places but face down. The first kind gives the
eigenvalue P + 1, the second kind P + Q^2. For p = q = 1 both are 2.

## The idea of the proof

Let X be the element for n cards, and let A be the simpler element that belongs to the shuffle in which no card is
turned over. The four products AA, AX, XA and XX can be written with A, X and the same two elements for n - 1
cards. These four relations lead from n - 1 cards to n cards. In each step only a table of 2 times 2 numbers has to
be understood, and its two eigenvalues are (j+1, l+1) and (j+1, l) if one starts from the pair (j, l). How often
each pair occurs can be read off at p = q = 1, where the question becomes one about a shuffle of cards with
weights, the Tsetlin library.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program knows only the definitions of the algebra. It builds the algebra for up to 5 cards, where it
has 3840 dimensions, and tests every formula of the proof and the eigenvalues, and for up to 4 cards also how often
they occur.

    python3 second_check.py

This takes about half a minute and shares no code with the first program. It describes the algebra in another way,
by its simple modules, and tests the theorem for up to 7 cards, where the algebra has 645120 dimensions. It also
counts the arrangements of up to 6 cards one by one and tests the other parts of the proof. Its last part tests
the formula of the second open question below.

Both programs run on GitHub after every change. They compute with whole numbers modulo the prime 2^61 - 1 and with
random parameters, and they cover only small decks. That the statement holds for every n rests on the proof, which
does not use them.

## Earlier work

- O. Ogievetsky and V. Petrova [1] introduced the element, stated the conjecture, and found the eigenvalues for
  p = q = 1, also for cards that can be turned into more than two positions. For p = q = 1 the eigenvalues with
  their multiplicities are also contained in a paper of J. R. Britnell and M. Wildon [2] and, for the first card in
  place of the last one, in a paper of F. Nakano, T. Sadahiro and T. Sakurai [8].
- For cards without faces the shuffle was studied by N. R. Wallach, by P. Diaconis, J. A. Fill and J. Pitman, and
  by R. M. Phatarfod. G. Lusztig [3] found the eigenvalues with the parameter q, and A. P. Isaev and O. V. Ogievetsky
  [4] gave another proof. The first of the four relations is known from there.
- The closest other work is by A. Ayyer, S. Brauner, J. de Gier and A. Schilling [5], who give every card a weight
  in the case without faces.
- The spectrum of the Tsetlin library is due to P. Donnelly, to S. Kapoor and E. M. Reingold, and to R. M.
  Phatarfod. K. S. Brown [6] proved a more general theorem. The paper includes a short proof.
- D. Zhao [7] quoted the statement as a conjecture in September 2026.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

- Is the element diagonalizable for general p and q? The programs find that it is for up to 7 cards and random
  parameters. For special parameters it can fail.
- Is there a similar formula if the cards can be turned into m > 2 positions, with m parameters in place of p? The
  paper states one that agrees with all tests, for m = 3, 4 and 5 and small decks. It is not proved.

## References

1. O. Ogievetsky and V. Petrova, [Cyclotomic shuffles](https://arxiv.org/abs/1712.06137), *Physics of Particles
   and Nuclei* 49 (2018), 867-872.
2. J. R. Britnell and M. Wildon, [Bell numbers, partition moves and the eigenvalues of the random-to-top shuffle in
   Dynkin types A, B and D](https://arxiv.org/abs/1507.04803), *Journal of Combinatorial Theory, Series A* 148
   (2017), 116-144.
3. G. Lusztig, [A q-analogue of an identity of N. Wallach](https://arxiv.org/abs/math/0311158), in: *Studies in Lie
   Theory*, Birkhäuser, 2006, 405-410.
4. A. P. Isaev and O. V. Ogievetsky, [Braids, shuffles and symmetrizers](https://arxiv.org/abs/0812.3974), *Journal
   of Physics A* 42 (2009), 304017.
5. A. Ayyer, S. Brauner, J. de Gier and A. Schilling, [q-deformations of the Tsetlin
   library](https://arxiv.org/abs/2601.21195v2), preprint, version 2, April 2026.
6. K. S. Brown, [Semigroups, rings, and Markov chains](https://arxiv.org/abs/math/0006145), *Journal of Theoretical
   Probability* 13 (2000), 871-938.
7. D. Zhao, [Remarks on the shuffle elements of Iwahori-Hecke algebras](https://arxiv.org/abs/2609.11345v2),
   preprint, version 2, September 2026.
8. F. Nakano, T. Sadahiro and T. Sakurai, [Top to random shuffles on colored
   permutations](https://arxiv.org/abs/2207.08071), *Discrete Applied Mathematics* 339 (2023), 336-348.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
