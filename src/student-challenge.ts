import 'crypto-lab-hidden-bit/experiments/style.css';
import {
  mountStudentWorkspace,
  type StudentExercise,
  type StudentWorkspace,
} from 'crypto-lab-hidden-bit/experiments';

import knapsackSolution from '../python/solutions/knapsack_bits.py?raw';
import knapsackStarter from '../python/starters/knapsack_bits.py?raw';
import { INFO_LIMIT, MAX_ROWS, REDUCE_LIMIT, WEIGHTS, createKnapsackChallenge } from './challenge/knapsack-bits';

/** The shared panel can also run JavaScript. This lab offers Python only, so this is never shown. */
const UNUSED_JAVASCRIPT = 'async function attack() { return []; }';

const API =
  `def recover(oracle) -> list[int]. oracle.info() returns a dictionary with "weights" (the ${WEIGHTS} public weights a_1 to a_${WEIGHTS}) and "ciphertext" (M). oracle.reduce(basis) takes a square list of 2 to ${MAX_ROWS} rows of whole numbers and returns the rows that this lab's LLL makes from them.`;

export const knapsackBits: StudentExercise<number[]> = {
  id: 'knapsack-bits',
  label: 'Read the message bits out of a reduced basis',
  description:
    `A toy Merkle-Hellman key hides a message of ${WEIGHTS} bits in one number, the ciphertext M. Build the lattice basis that Exhibit 6 calls basis (2.4) from the public weights and M, reduce it, and find the row that holds the bits.`,
  inputHint:
    `Return a list of ${WEIGHTS} numbers, each 0 or 1, for example [0, 1, 1, 0, 1, 0, 0, 1, 0, 1]. Bit i belongs to weight a_i, in the order that oracle.info() gives the weights.`,
  apiHint: API,
  metric: {
    kind: 'recovery',
    explanation:
      `Success is the share of fresh games you won. A game counts as won only when your bits encrypt to the ciphertext and come out of a row that oracle.reduce returned for basis (2.4) of that game. The result is about these toy keys with ${WEIGHTS} weights. It says nothing about lattice-based standards such as ML-KEM.`,
  },
  card: {
    construction:
      `The private key is a superincreasing list a': every number is larger than all earlier numbers together. It also has a modulus m and a multiplier w. The public weights are a_i = w * a'_i mod m. A message x of ${WEIGHTS} bits becomes the ciphertext M = x_1 * a_1 + x_2 * a_2 + ... + x_${WEIGHTS} * a_${WEIGHTS}. Each public weight has at most 17 bits, so the density ${WEIGHTS} / log2(largest weight) is about 0.61.`,
    game:
      `Basis (2.4) has ${MAX_ROWS} rows of ${MAX_ROWS} numbers. Row i, for i from 1 to ${WEIGHTS}, has 1 in place i and -a_i in place ${MAX_ROWS}. Row ${MAX_ROWS} has M in place ${MAX_ROWS}. All other numbers are 0. Give this basis to oracle.reduce. A reduced row gives bits when only one number other than 0, such as 1 or -1, appears among its first ${WEIGHTS} numbers: then 0 means bit 0, and the other number means bit 1. If no row gives bits that encrypt to M, do the same with sum(a) - M in place of M, and flip every bit you read.`,
    budget:
      `Reading the public weights and M is free, up to ${INFO_LIMIT} times. You may call oracle.reduce at most ${REDUCE_LIMIT} times per game: once for M and once for sum(a) - M. You get one answer per game.`,
    predict:
      'The message vector (x_1, ..., x_10, 0) is in this lattice, and its length is at most 3. The rows you start with are much longer, because each one ends with a large number: a public weight with a minus sign, or M. Before you run anything, decide how often LLL will put the message vector into the reduced basis: never, sometimes or almost always.',
    notes: [
      'Exhibit 6 prints the same kind of basis for its own key. There the ciphertext is also called S: S and M are the same number. Compare your basis with it if your program does not win.',
      'Use exactly basis (2.4), with the same signs and the same order of rows. Other bases can also work for this attack, but this game does not count them.',
      'With only 1,024 possible messages, a program could also try them all. This game measures the lattice attack, so a program that never reduces basis (2.4) of the game cannot win, even with the right bits. The game compares your bits with the reduced rows, but it cannot see how you found them. Read them out of a row: with 100 weights, no program could try every message.',
    ],
    links: [
      {
        href: 'https://doi.org/10.1145/2455.2461',
        label: 'Lagarias and Odlyzko (1985), Solving low-density subset sum problems: the source of basis (2.4) and of the attack in Exhibit 6',
      },
      {
        href: 'https://doi.org/10.1109/TIT.1978.1055927',
        label: 'Merkle and Hellman (1978), Hiding information and signatures in trapdoor knapsacks: the toy cryptosystem',
      },
    ],
  },
  starter: UNUSED_JAVASCRIPT,
  python: { starter: knapsackStarter, apiHint: API },
  worked: {
    source: UNUSED_JAVASCRIPT,
    pythonSource: knapsackSolution,
    title: 'Build basis (2.4), reduce it and read the short row',
    prediction:
      'Almost every game is won. In 4,000 fresh games measured with this lab\'s LLL, the worked program won all 4,000. In 3,995 of them, the first pass with M already gave the bits.',
    explanation:
      `Add the rows whose message bit is 1, then add the last row. The first ${WEIGHTS} numbers become the message bits. The last number becomes M minus the sum of the chosen weights, which is 0. So (x_1, ..., x_${WEIGHTS}, 0) is a vector of this lattice, and it is very short. LLL rewrites the basis so that its rows become short, and they stay in the same lattice. At this low density, the message vector is among the shortest vectors of the lattice, so it almost always appears as a reduced row, sometimes with -1 in place of 1. The second pass uses the target sum(a) - M, whose message is the flipped message. It helps in the rare games where the first pass finds nothing. The attack never learns the private key: it reads one message at a time. Finding which weights add up to M is called subset sum. It is NP-complete: no fast method is known that solves every instance. That statement is about the hardest instances. A Merkle-Hellman key gives a special instance, with weights made from a superincreasing list. This lab has no repaired version: Merkle-Hellman is historical and broken. Exhibit 6 shows that the same attack fails more often when the density is higher.`,
  },
  createGame: () => createKnapsackChallenge(),
};

const RETURN_TYPE =
  `In this lab, <code>recover(oracle)</code> returns a list of ${WEIGHTS} bits, for example <code>return [0, 1, 1, 0, 1, 0, 0, 1, 0, 1]</code>. <code>oracle.reduce(basis)</code> returns a list of rows.`;

export function mountLllBreakChallenge(panel: HTMLElement): StudentWorkspace {
  panel.classList.add('student-workspace');
  return mountStudentWorkspace(panel, {
    exercises: [knapsackBits],
    kind: 'Recover',
    level: 'Advanced',
    heading: 'Challenge',
    kicker: 'STUDENT-WRITTEN PYTHON',
    goal: 'Recover the message bits of a toy knapsack ciphertext from public data alone, with the lattice attack of Exhibit 6.',
    intro:
      'In Exhibit 6 the page ran the lattice attack for you. Now you write it yourself in Python and measure how often it works. Your program gets only the public weights and the ciphertext of a fresh toy Merkle-Hellman key. It builds the lattice basis, asks this lab\'s LLL to reduce it, and reads the message bits out of a short row.',
    rules:
      `Every game makes a new key with ${WEIGHTS} public weights and a new random message of ${WEIGHTS} bits, not all 0 and not all 1. You win a game when both of these are true: your bits encrypt to the ciphertext M, and they come out of a row that oracle.reduce returned for basis (2.4) of this game. The card below describes this basis. An exception, a wrong return type, too many calls or a timeout stops the run as an error. It is never counted as a win.`,
    runtimeHint:
      'Every game starts your program again from the beginning, with a new key and a new message. Your Python runs inside this page, in a separate worker. oracle.reduce runs in the page and takes a fraction of a second. A program that needs more than 4 seconds for one game is stopped, and the next run starts clean.',
    traceHint:
      `This shows the calls your program made and what came back. The rows of a basis are written one after another, so ${MAX_ROWS} rows of ${MAX_ROWS} numbers appear as one long list.`,
    languages: ['python'],
    classroom: {
      title: 'A classroom experiment',
      steps: [
        'Run the starter without changing it. Read why the game is lost.',
        'On paper, add the rows of basis (2.4) whose message bit is 1, and the last row. Show that the result is (x_1, ..., x_10, 0).',
        'Write the program. Compare your measured success with your prediction.',
        'Remove the call to oracle.reduce and read the rows of the basis you built. Explain which messages these rows could give, and why that is almost never your message.',
        'Work out how many different messages a key with 100 weights has. Explain why trying them all stops working long before that size.',
      ],
      handIn: 'Hand in your program, the exported results and your answers to steps 2, 4 and 5.',
    },
    defaultTrials: 10,
    maxTrials: 20,
    pythonKit: { href: 'lll-break-python-kit.zip', label: 'Download the Python kit' },
    exportFilename: 'lll-break-challenge.json',
    onMount: (mounted) => {
      // The shared quick reference says that recover() returns bytes. In this lab it returns a list of bits.
      for (const item of mounted.querySelectorAll('#student-python-reference li')) {
        const text = item.textContent ?? '';
        if (text.includes('recover returns bytes')) item.innerHTML = RETURN_TYPE;
        else if (text.includes('byte format on the card')) item.remove();
      }
      // The printed text and the section around it share one name. Give the inner box its own.
      const printed = mounted.querySelector('#student-output');
      printed?.removeAttribute('aria-labelledby');
      printed?.setAttribute('aria-label', 'Printed text');
    },
  });
}
