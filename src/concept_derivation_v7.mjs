// src/concept_derivation_v7.mjs
// First-Principles Concept Acquisition & Multi-Hop Causal Derivation Engine (v7)
// Node 22 + Deno (Supabase Edge Function) compatible, zero external dependencies.
import { inflateRawSync as __v7Inflate } from 'node:zlib';

const __V7_DATA_B64 = "rX1tV1RXtu5f2YeRvneXFlDvgOkkQxGDNwl4wX45neQ4CimVm6LgFpBuuytnoJYeIhg1QiwTMGW3L5hDukskCh384v16R/If/EgV/+HOZ8611l571y6k7+nRHanatdfea833Odecc/2pra/t0IcfxqNt/W3RtsZcpXFlgT70nx8tTpzNFdqi8Y5YrDsap/8lOhLRdDIaT8YTH0c/TNBNObpz9/Za/cEqhuTyYzPjbdEUDUhkonEMKszk89EkDU12YUwy2vb+GN1af7i2e3WtDd+mz/GgTEdPCq+Ixjp6aGCmK5pOxGhEKtp2BG+pr1frDzfkRUdyxfN5eVdPRyyeSETxv3hHuisajyei3T09NDBN92HcsyVZ0JGJ4gRWE+voprUkMaQjlop2d0W7Y3G6PxNt68VqLpXl/t5scYQH0G1xGpHiEel0lKYWj3VnaEhXtG0AMHs0J0MGxqY1zAADui9Ng5J4TZrgkYoBBN3RtkEMuliTQYN/OC9D0h09PT20ch6SSkVT3YB0iob0RNuOYWqLC/W/rDYq9+sPa/T1WH5mojhWIODEu2ko3d3FQ+lTiqCR6caq4jGaFsOvfL9RAfAGclhVItYB/HTTCEERfYrJCKKEgSxGXKzsXt0UiA9PjDK4E4kOzDGaBJqIEnpi0VQPQEFgb/vgLEY9mtt5vom3Xa3Q1w+yZwu5KRmb6kjGGCCEqiQgmo52JbsxmMjicB5AWcIK63/brF8tt+HazPhYgccSeXQngDYMztBgmnq6iwcThQyDpnaeLwtEh8fyY6d5kd0dse40UIdRNG9aW1d3FwYRdZzAC1c26d8T5yamJs9NFGem2qJJWlhXCpgjEumI90QB2BgTPKGmbRh4uPMYb5nJn5kp0gCijwzQhvvT3dFu3B8D6RI+2np5Wbe3FU2dyyuUJdMdtHy6g1bUQYO7aHaJNMOfCORwkYFRrj/Y2Hl6H5AonsWCkj3EJYy2pKCtiyCRTvAwIpL3MGprW1B2YmI6OyWQp2ExLCOaIrQRGBOpZDQVB5MkYiB0GSYI683mTwsXxzpiXaCPFCQAoZqIuAfLShCBDJ/GmKv3G1ub9Vs3AI3T2YKQSCrV0ZMGNDAuCTGQimaSSQwkGjk5xjw221jZoH8FzSfHprMFGdvV0U3sleKxafqnKxPNpHmiRCK/BnnVFoku5Z2/zhay8s40IY1oPs3jMoRsgkuGoZkg6ugFNHcvrNXvLdf/usFoKE6My0Aiix56hwwEGvFCnixRyAcFJuiVndpsfX6u8XCOCbpwNkskTThM00qJb7pktoRNosuuOMiLpF/bMXBdY71K/x5nyZNOd3QTzrv59m6aJEGpK8OSFIQygdtfLNZry8R1mOTESDY/TcOIuZPJaI8M6wa+aRgjohsiB1OkyW3PsQA6/Ukuz2MyYM8YD+oBr/UQr/HUiE56Z8AuP6yRFOYXTU7mCESZJIGcQBCXQcKfqTSkNlHJ7wpCko3bkD2/GysQBWTSHbT+uJBIBoyWiPbEIA6IvdveBV3t1OaEHN/NKomd6enoSkCJyIIgizPEykBykgjkXQZbdZbkiFDHu7niuCKPrgQjF+QBoQyOURBMQoJMARRbSnwfLk7lCmM0yS7CElFePM2jIPToAT0pwCIJ0cHvuzxbr6r3DefyOfU6gjwYLMMjgeAY4SEFskpCu4Cs6psLIKu/bUPDgKrA3F3EpjFQLw8k+oJqI/GPgUQZ72l6fPhi9wq4+73i+clpkEh3sqOrh/k7BbXBsiTJdJwkEhkawQtJPm6VhQGGZkbGhAG6SZxkwOFpxeGEjVQMdEwIahsuCrdCnN+riuIdJlVVmJbBXR0ZKFCM7SEBTaIknWJ8EK38K0vJDaMJ/nV6uiijCDox8DnBpQMqmOggw3IvBXLhVz6aJQkGombI/m6sSGJZ1DaGAI8YTMhL0JMyDKAU1M+IqB96L7Td5iyT9sSIDE3we9M8lMiV4JVJgwZSUEHgovp3NaJsYOZarV5mLTSRPz8ymmNV0pPGIvGABAQvVFimG1qWhGLbSci13csLwE75vkDqZO70uUJOQNVDGoUYPi0MQkzcxTqdtDUhQ7BDo2W5QzPT5xQlkQIhYUqsn2YbKk5ytSvOqyU6GjqHgUREgtNzStXGYwlwbo+MgXant4lJRDR0YhQTXVisr2zLuBPEX1k9MtMBCyCmX5fpIRuHl0hUdPgsY3RWFOWn4Px4jOQubCdZGLFYBqoZdEfapq13lBXERv2Wlp/ZURGfZG11pMCHgoweFoHdGahlEjhtxwuiYmWGx5WCIE7oEF2OQV3dLAjTaQxKE+UM86C/bDfKK6wbYBqRgdPFJhjPLyOiKcZWHpTRCIumud35Wv27VRKGYH+i7fGJwnnYb/SSDPgf0CADJE701p0EONJQSGzCXl4EXzGBn8zl8zNC4vFEVwerdqYV+koDM/xWIpXjSh4KjS6CzI4T6tgeg7kC9sc4aJU4ZEeMV0iU8lsRccv1y5Aav80V2MxMEkuApmQQTEwa1wV8k+Rp64Vwa5Q3lZJWJlU8yTRCyo5Yl0yIBDFDsgsCmEDadiSrFKYYzVm1qGQXcxyP6aYxtJg0iwoyn9ve5zF3Z6GcmXXezxamz2ULMrIbb0vSyDjAQWyUZvstDSLJyQTlZb059TKyIuIJPYSQ3o0xDHuijxMsCBfLRMRYGsC4KBR2opidyk2Mnh83T/FeTHNPwTuABM/AvB3V5q03fsAenOpIpPTgFIuaNNsjRKttJ8bVFIj/Hi8Kw58gOZ5TbglRGnG892ainzTLKZKYbcPjbMivQVeJmZwd11AmkySZ0QPJMCc5nGZlShqsrQ+yorFcpbfu3oKy75spTkyqgUzhMpCkKmnSNCurDFHOu6OsUmfr1xcg4UQ/Zkcn8mNKzqS7OhJpazChtoeXSiR0EmyyW66JPD2ZK46oMTAwvDE0Pp0BCRHhth09D9guLkJ5MJCE/o6en5osTigazJBu1MMxHoY5v5PIqX+C7eVZwUr/RF7hJJOy3klgJYMpzd4HKbG2PtYdX23IRPv0PDO0NgOYlBoDbiS503aS8TinHMST52byapC9OOIsmmG6B+DsIsr51xGl3DRQSLkZsHQlISw0sWNghrmEBFHb+56sV27szLTSEHHYG136jYR4iIEEKL4LDvMZTHOpAmAy9vqzZxTqyNpIwcjDOBBat7J8u6CWsuKZ7l6aq38LoXGSuDKb53HdrLTTPI4WGCP9lAEkyYlp+w3LtsvA3mWI4JMzhbNT0+xtkqkBw5z+l2ArnaDUxdKmCyqJPUZtEQ0ZNdad6SDrv4vfBVnVrSxRkq9tgyyhKuT33RdsD04pZPfEgONufpWIgG5moa4umMaCApCzaImiMmnipOgJ6D1mGMwhHkYkcmKaRduTnU0I+xP57LT4iSSTOiA4YzIKWpPUrqyLqOQwG7485t2J/CjuzwBb8Tjfzx5HKtrNbg69r63/rAqJsLr8IFc8PVM8D+c51pGGw8ajYuxukHwHWZE923Yyz9ia07SoLd9ELMX2stBGJiGKj0mY9GHbCbF64Fu+n8uO4v4uLDwlOILDkCKzAaxJhkfbkTFl7hK81zbEZzgyNjVOVgeGdnMYJS0zxFNgq4B+CevkG2KG1zcg9RjFJybyyjJLxHqwooxeGlm63ez9EtraDk8rpUcEdWl2dx5oPjw1DegTxSTiMQaGxhhRv4Riuok8htiXImvlOqA/REILDnqC32FIg9xRsrEZjkQbx7R6uHtTxM6xYrZwWsUhYB6DFEnv6QgGY60bD1evEoMqq0MXGRqS4CE9MiTNJkQ3CIP92aXLMCEk9HB6WsnUBBkB0ABdLAd4XIpXRYYjIRdTvFLVqJ4Q6Z9IcmxJBilXPc2Bhx7onKzRObuXLphXktqZznqvJXvAPCKtHsGWVQ/Ryq8w3a9rWCSP/VUxq4eRhZrUb+5W43p4HBHNwCTryh9255T2GMhNTs/ood5CSSLwyEwMKqsHJDNjIlBYr8w4PzOtyYa0rB6c0K/t5sGgm3EVz3i8SIwuyDw8TjaCwmYq6b1ZjeXYTg+CcizZZ5Vk71WmGZkATUNYgRA3tx35hAOG5d0LXsDwExWcDBmY4fhfD4wYiOfG3ysIT15XEOrN5sfOTBTVMtPx5tE8UyKiviltEpKZNidBDnlG31iBxK7GbDrR9AwOxpAIIRrn5X5RIcdJxOgx8n/VuOaZsxFE3gUJJ7aCHlfq1zYhuDdFYBVGyZv9VA3vbhqeTPNwIqgBdpwub9bXlRk8MDGiIZbuaRqY4nhYDOHcovJeqguC1/ezvy/mNJtmMsGhKRbG8Rg8JkC7/u1a/doioK1cWnKaigRvxbQZrJnEngxWeJYnEF0dZZF5bRG+HgP66MyIAnIGq037BuIfHok4Hkv2+eX6042d5+wP57IjE8WzajBWnAkfDPpij+2pJq6Jc4omu2LsHYYOI+rqnxLlL3Dq19G5RBfW2B0+jMjqg2kJqyovvKz0yge5selCTr8Zq+0JfQQiwEc5NDJ/v/6wLJQpVsvRbHGcpPeoWC6Jbo7zxcKfQiQ2xPHdP2MWO+vayZ3IFabPKvsg0c3iPB7+BKKy3oIEuRR9z88pd2ZiMkcMpmimGxZ3PBH+EMiwcxLy2q2oMPHA2DkthbozrLPCx6YQM1dSjFiEaJa55Fg+V5xQPNLNyi8VPh4RwdMcX1hF6PPFouKyianTenwPa8BwskP4+P1PZfODhBNcVUbk+2PkhI9rzdGTFPUb+gSivZNTEqGAwzNfZUO+UMgRKbEG7kmJBg4djZ2Hs2KkwYegB1wByw1yPHOK9bGMD6HFj7HVcehPbX/MnTmDv59MtB2CB7P79eru0g+Napno2v0d/RihJ5KBeait78yZHGmzT3POwMzpfC5bdHrPZYtnYVmOToxj9Dc3GndvvHxOvv7OZq1RfoJfcvR09nBITXwz69Djd55u1x9sO+QvN+5s0lt2nladxg/4slO7QJfL9BAa4DTm78Onvrfs1K/eqF8gxbjoyCswwZWKg0BE9QFP0nnL+Z3T7gxHGncvEyURZ3TQy8npI43E779DFp8jE3PgVz7YbHz3wnl15UuHhzceIiaMlf6Bbn9/zCXxFnF+6fS6yY44Phxz0/SBbpjMThtAffTR1AGaC/4IwEqAZumPp97BH98vbZ9F26bO5fL5UwUP2rLUH681Hs05ZJS6CJJ8dZOu0RenYAB/ojhG4ncym3f+5wy5CTPjhIDxkVzR6XT68oSS4kTBGcazp/aBCvnFqV/csEH9pNz4ZqHxqOw0bt8ggdR4RNfuzzaWy65MLwJ479SWaWKEkKiCZGN5dffmMqNCIFtfBxM37sw6gPjVH/ZAxb0nDuyHu3ge46GgkOC4cfqaoP+Sr2YfRjROBt3CWwlgYpg+MG6Gc/QpZeGElwOQy5xLNjhLco0RQt9kvvyNJ1GSafGFe0861FVB2lguPzpWOGvQFiRmt1Fb3b1+w6BrWI9whGP2g5SlOZCjJgVeSP3WfVIQjqZ1WggTElgHM6jed+q1xZ2tBxjoYdJjFRqoOKSxQnhderF7Z5H04+7F+/xrpdy4dCGcW4g26s9m1UM1Vgyr7NRuSECe0TKQxeySU3rS9Oh4jAjF8T3EjU+9XE/gv8lXF55FiMhoapXdpQ162hJEwPqCWlTj0Q2DUANo5jOGdUlgbV3w8EPIyk5PjI+dPlWEhzDl8Zki+VoF8euHZVdd2L2wRngweDvMg50hGbxfTgJ+bt9olJebZRj2Y8o7W8RXswDS7vXPd55XnZ0nCGb/o3LqVtRp4hy6fFPj4ZibSjiT4yKzMl3qIwSZfHnTGQTLeMzCkwccDVhK3jWBTIlDoavWBYEvLigQE8xzSgTlzpLX+OnY9HlbvgFkKwsEtfr1sts34OmSpkH7UCJPfyCxu7Ne2116zCRNxvhf1pRKAInKTwr6jYVrfBP9BFB+96KxvM265MICIlHzW3SZNcqlC/WF2Ub1ArHOAzBLKGJOZGfyRGOHSA9gPz7ivO0MutjUx6fePLREBh8HXCQH8EUXO0z41E+fEjEjyHpfzd4adNyfFvsG3kK8NhJ1cOmYuhTvSCV9Mk3LKQ3Gkh/gpY8+GukboH+AizEym/5IVycKp3JkSp61cMGoJBHgSXj3eJ/Bx3Ez0OmTgfvAB31d3wAAdy8R9d+/ST8qbDjx+nc1xRaEmcbdByyAhNHra89ILmnxwncSoupfbQMvJDUIKfVrNZJf5cbXi7tLwlhXFryJ/6O8c9NxG5U54s1DzpHc20eizsDbg5Fwfrpl5JqL7A7BM5I2nE/+R+f4RN7CjAYoI0dPreRhANcFCUDR8b74OwpJkxP5bJFuGhnL29yy+8XmzvMtgqFbf1amT/UHVc8C8A/Zh2y6s6mkL364+wC8cpEtpkb1piOaxJLC8iDWM5bogvppfP4COGvUFpAE8u0aRAW4prpEpBiOCJ90dbUWmatE6NIGGxArQMoh5/irCz8SgI8U5W9vXv4eoz8aDbgF5sTQMH1gyrjyJZBmgKW4GuqRvtAaQINfP64/um/Ib4lpaGsZknp9wyDQPKJk4F0yqGHNf+o02bfZ09O5okHSVDsIawtxW4eG7qw/dqfazW0GX1PtvfqaM3HG6T8/UhwbdQaLI2PT2bxBn8grQp9+pEHfbmWbF6J/0Gv5YW23suRMWT8ARbVVwgpMA8Bnq0xWmYcY/82zziS83Pn7jqgtZ/eb1cbiGngUeuqbBa3G2cjQmrn+7E7j7r1wc25q0k3HfgE+mZp8ue4mkx1J/e2pm0j/woi9+qMb9flV4rSFxtYG+B9Cr9+dmowwPdHlbdKSmy4GRvQkZXaNR4/YR7gIEseKeWqrBpNTYLUP2z9+h1mRsVLyXTMIkssCI/lsgOP9ANyfOz9yamrSQ/ukIyhxGxe3SdIJ5jx0TyoUK9bfB4YttDhxGNZE5JOBa2yZl+8CWEGCcBuPLjTKVaKGqBPvjr2sRR0iTV66A3yEcyb94t328rmM5A8/XzqY+JlM795Xn9/rNThD6Ku8uTtPRuSC28+/9UedyfeyzqvP55xEmoSobOojjPFwwx0ilOKuAU9MksybmmQLgldQ8r5zWp733SzNuyTQKwnliK2uiKdkPimDHo9y3/nlv3yYbf9jrL3n4wjR5Tv/8iF9pAsv118+/TjioTVh4fXlusEsCfQQzNIN/2zcJl6DWzIU64+Jry9ukzEpKE74USxsFo5k/s2P5oSF5jij+S0LybdvKAz39r+6ePEt/tfDMpk4hOV1csWr5PZtbTBrkuDQWZUWmhOCupfrHqiTNqifalATOhsr282gfvpPB3XydWxUXcJ27+MN0gwE5lhPR9oHaEiwcDDTL34gy1h8/PmSMkXrj4yfhL3oywsQcIBvmWAKuHtXLvE/HtjTsQAPJRVwnwK4IxOF0VOirCwLQtm/yoogAxif7nqO6REa5ZzQo14P3PrNG8amtg0E26hn7bOywbZrhDXxyib7dWys27Y4XNllzw5vbFUaX9caT284P228uvD3Tvz7I6maWdLGYp8w3i6taDudRP+juXBc4OXk3cQ6UtB/sv4ovpI8ind0KYioOUVJO+GiGHCyPmObvwXLHPNhK53npOzzI0XrlyNF+clzVfkxLLTEpjDQL8kFW57xGq2g0egYoTJn8JrPFc5On2vC6uYmzdiHyvflxtcjsoXnBPwaJ5bEzRpAIo4qzIy9HFUAodeNp1PsaJLt9hZ9S5pv0BQuiR3xPA2bePYfqXQiIQ120p9iDcRjGeW5suDVF3u8i0/1xTg/PAwBDKgSQImvCpoauFPTxVDwkp6Dtaq/aXs+6hw52udnoGH1BKcTv/2D0Dfuzs7zKolAYglslLMxTvhY2UZmxpbyU6+GeEKvcYHU7Ikl5yovnxu4wwVC/MZHSvB2+Cqtwo4kCPK6kz0ar5m4OLSM8mSqu8kV8mAvUCxZF4xj5F2TNUOc0ZvpX4MqgxtCVjE3NVHIFk7nPEQ9/aH+3WUHobLqEvld2rMAtL/YbNxdo2sGU0N6uHM0l584nc0HVYoMlhjSy+fybIOxn3XcCj4TJEqIMFOu1KRtXped3Ss/sD91e418JS01yc6GULtYq9+okI+r3C/igZtwmuH7Xvxr49ki27gaXhwh10tVtr3MtoXTJc+U92gvnKmgfv1O/RYLP4CPXIjGvZpTf/QFvVgzo36PTQas6n9ozN+vV9VGlTvUOzgoAhFp/Q83OmEWIF5JzhcL0yg70n/brN9aZnIZUPLcsW0rj2x4RiWDv9KoRlXJwz6CGoXRGd53OJX7/dlA8Lx+YQHBRmRekS5S8dhXc18eb4o0tf9mbPrcaDH7ewRmj+tHqhCt47bziH3QRkD/QUntXqhBne3eqUCEHCN9kSe5UYw6A4NsSvUO0H/HSL07hIgIRhgLwaYZ43kFQ1RqzwRxd5HJHOh9PEs3QSUKEnc2PydW3707J5EW+uVmCJkcYz+bnW765/ibWiTEG1ub3iOdOuH3EQbjYVCk9VoNQgmx3/+oGkmBNRFN9LuwWmIdiQiZLv/piDmjL6c6ujK+fRMCmh3PpQu1ZfuCieILbn0XygQODnj95l0IDkMZATIZDZIJAiREJoo+Dh4n2X1wqJlEjhLRTXuBe8ftO/rufsliaWH3Igc8Dh4nNtiYg8xYuhfxSRAjQCxygZ1BThX+DPGfAbG/aX5sAImYEXMbDyMpAa2M2I0QDJIHy+ywP/2BiGAfsgIvGaKXEAXw2zv55fJtoL9Xfxyy3EDs7F5ZfPkc+7xXZhFIEJdAOep9h4edxpVrmh/Eba9v0UzLIdszgo2S7wIQKzDkCxo8jOyjjGyA8PaaaPiaeBiTOeSf/6+ZsyLbDc419F0oVpJd17YbP642HqztrC9AEl2uGNT3B5+xP2QzUqCQ2Rhx6hXe+GAN6fG2vSuzVWbBf3cO903avh4j1kjQiArU/Tx7wPZSEB0pR2gqWqDurG/BdP6HNIRQ0k9P2mXSapI+TcCx0iR5MW87Cf43zv/CeZnfNB5jkgwMJzBxtwcMRg/vh62QoDvcDF3Blzi+wBGzxIDGUMlgiNH+4+o7hKZ3DJ4CP7+oBH62SIAjdtPIQDp1jkRB0Wc7EEQ4VH33QWOp6qpv9VqlLpOSbTse7PSbwfsiBcLH7uJ2kxbgzTt/NBXbcg/XmEtr5OFc0H7Qs8f16wuiAG7uPN9WBLB7dYswSw7r0u6lZVYKtcd0k47y8dT3RPd0+5EZAv5Y+wlI+r5p+ueD3JtOK+T6cbuERGYTk8NKhgcSsCvJc486ePTge7jaP3FmPFsoOH0JD7UMXEYXQ7vkXZAl+C5gGSWBoWwz1UqCRKAzjLcVYzcerfCu2gJxys7TskFirxqSG6UfnOHz9LDxfSLSikkwo83fNyaLqxicZe8LI8U761tzNjODebEFvlObI5Hp1K/cglU/GYjW3q6RpPTwD07eWlZ2WQuzntfsme1izPcPfjDY/v6vPhgkrfy97BA2bm80bn+/u3QH21kiG+D3WlZdPJpsrz+voRhgHtvLjduLUeLa6E/r7fVnc7vX13iHSEd5XPoZQgkBoCrS37aQYCpZosaGAxdrdMyWNM54N7Y4MU7YO23HKEADXz1o3HuCEMXucqWxPeekCgcT3i6sN8hx+//PNurfzB37wKPoR+IbUlYcRyOX7A4iCo4Go0CaFCieSmLJTUSdDII/SDcAVRvz30qNqJJ5NP+fu3cXjHC3zX52qFfrj2FYf15fmIVqaPJX/j2ZcT4h+5adJ7bvv/rxdZENWY1z0FExwYOOLEat5aDjMmh+NqkropbdzM+zhDXiKqQmLVas7/fuqy/i7yOjklD6xbJFEjcQ4IOFK5IdtxuEG/yVBHn0ZwN/Urzf9dFHB/EnUdKoZzIoTI+Fk0LFRw2pgiNvEjrwj3K8n//ZRAASSEWd7lD0Q5CL5sYfWHJB9GMX5c6sNULYHjtK18vsyT+bU0QAq3z2n4FyQrg49M+3GvNroDbzEmO0WegNcLyb+nk26tjgD5BDo/IAKYWohdhEKQ8N6cYQNSMiI+grVC2aB1gE4j22ZKNeS/RTI9mp3Kmp6eyIp55JfNzGFqZ7GP6lJ7qaxLpzhAY7w9NNO6EXa4RifoZnpV2suf2HWSib7UG3/9WFvzPzYaeZMAVL9sv79G2V8WKInicifv6Cl3jT+GobfhF2UhVGeYMMGxBfPyZXm71v0p64oqw95cvXl39EQLgZ3YeHjg86iISWq4255cZy+ZCDRBRXtk87+wYijGkvoIFvnv+Kb2pf0dXxHmOoKYfdFe6ALTYk33/4nmw3xEt4vHH1scOGJZPif0GCf01Z9/HYy62XW+QCYuON7vF0vcZbyQBOtmkAmxIeW1uE51BZLYm5qBMZ+FajK3K4DKpgaXF6bNSXRMK7fkgf4dlVVKTOkxPq/r0ogQ3kx/W17b1pgRRylZOjdtZfgICXxecOUCcrBYX9qo6g+LcmWzjfcpdS4IsS6r9yy2E3Oa7yqpy31MMI6oC4ZF8ZjPb35t32LsYke9ipDs5FEbfMjccEx/2uZKME91zdBCekiDvhSvKKt/NqbznIHEqIWV0vlwTydoCP6YActhf4wyg7XdKYQ4rDJ1mDQKxup/alxhd9fR3XqqgoMkvAR+9lJdlzgf/Qta8fE152nm8y4N5y2vMTZ19dvPDq4ux72YhESWpfMqbv3vRcm/q1RZMLcLGFoaUxAuzIEp1OCacse1QQ2By9uonbEOUgkbq27cTTHV0cB8OPV4h5ejoS5jvvszmJtL21Q7BSiSHEAn4NKS/kzRz+RLjwYtH65j2BaadCEZVzRmQ4C9S+gZvPOYeKC3zWZDNLCDcSyMT5UZF918hL1oXXloO8EjFYkMWF+6oa2D4rVhBjgGLbtUMQa0BfOuaJOWECLQQVq3CWCXjIo3X9wJKBsvrUTPRK2hHdyyeDMsQjTiGQbWeKysa0t8UkEQdpw+McUTdr/EF5wIIo795F1HZt25fP0xx1RIrL1zV2O49FncGoMwBTRF4G+PbLdlUEW6KoFHiw6cgrgDY1IiQ05crOlt4OQpyJ2Ojrx8rzVMgzk9UppuGJpOYuWtMhtePWLn84VGgDCLJIb5q1m0+QYt/W6td0aJveZUzdtW2SeLGXtV61m0oqprLmdnXjivPplCMGj/i3+L1cc9sTKfzq4Z4nYG3OnVPoYZVEGAJiR8emJnPFKdsNDc7JhdlzrYYaiNpy4+p9LNiw6vv0nImCc9Q8xjk2UbQCDHtiHlUFt6oadSrTtKrxSCaDRBP0furWqo4rcGC1foOxpuLjHlQtzCmWlhfUv/3cztiCI9yo3mxsfO7s3lzGNjn5rdjJ9TbyfrwfruzM88CmkBjIV2GqurrmmofhRzFCDChtti60wzORXfJkhvFK9MCV4d4PvO9u4dQ8qRRASkmwxoGGu9h21fgofZplhI/mivjz+2w2z6mtIwgEnbM5WswYtQxObSS3d6ui1AKbqueyY8TcZuS+kIxK4DuLQozq4czM/Hxh9i+gQqqahx2UrHDsTSWFqdsli0t5GcrJISgjmvRoqVXeJF5iwgo2am41YUZduXALlm31htgvHBRSuWnIpd36np/WmCc5cXlL7uRMS9LdV7c40fvqg0gYjkcmHYVmsG8Az/RjENUydxUxFhmtIMbhpUdfILcPu4+BZ5UEs7xtMO6VvyjYeszhHv/gmJcjW5hGWU8+d3omny0KD0/tU3yXpY7FFsOka5WQDdvzgdITmQ/03a24tqgkPd8sKbX7QdOOGD196UL96SyCDwZlrA9Ynm+ofQNQS60W7p3Q+g1l2FgHRz9EakZjaUnFnqo3AjqZ7mezY2kBm9m8syRkuX4J1OBPSthwZJeB3E2nCQ0+1lYlHjXJoODfS951gahmcSTefnBMtops5Ek6wBhSuk9NTtBvHgnoRbrclOcJIOZt//MI5wSP2B/il+411jmpwoCL1yrpucQscg1yFunIwuJ0zQvpk6qUOEK0GS6SSLBFzpuOC7fIFrjN2+T1e7PhWLZpy7W9QahsoGd9Q3kK7Bby53L9b9uQxiq35m0v88Y1ov/lcyNNImFmsxuPdyuhHm9X9dMLN6DEe7rUde/q0oKb6tEq4NmsEgrtsaD0ZwRKds2NkkEiPuGPwjp+F8QTJfyeXNDiqamJ/EwgJRv2vGEVV7x8WqAhiN9goDPsDdwXTSiIqSzllU24DS42/QZF34YzOufZVzbFGONt4wrMYt44QHLbRkhatvvfZdNBbT2IMKbr/z3i1wBqQvxo/54knExvVzKiOP/KAiZJQ/zqkJN6rK0kO8NQbDMVhNutbEvwgUzAeDtHm/hnBLG+fmxZZxr2JYDwtjD4XVbgtJaSQUjJzKjU2FpWnww+JaowPfZpaGHE7p1lgNFXGNGXtcILemBTYYR2jwhJvPVZv1f1rLZapbFyU0ccqtxUiOskXKvA7u6D+voLZ2f7e5ED4oeVJUXk0gos/TUx5cifulMhU44douUyB9/4vsYSUohETgSKJNTjw3X+4WKRW4BMHXI+IQ/68MvnuT9Muu192c6hk2KO9bEnzObzhtraVe74J1AYgLFYbwbJG58TObMQIhOABAZ5jAg9QsEQpGhNfVmJtfy18ey+l4Wvwe/PFsK2L9zikg07/y3mk9prosWWPDR71ReSTYRfCPlF4lg7AE1IUqvzMofkVmcIt+4P2fNkdJdh7xDHkwp3DPbBKmSp6Q1ig1X1ydHPgqqW7fP1Gnh4fnXnadkdOjrMAekQEuUglC+8gc32MFQLIqNKjwgD1/ldipkZb07j3kbj7pqEA82vRpOT3cJTcnwgE3+Qq3tQdviw5qiJEy0imenksATL2L6wA8T0CEYaP6VkEgckBb8auHD1RkmjTwrPpjlOeDo7nc2fn5q2dv2xEGOG65/3hUF4U/NVtlEZYUjUAgstXYUlRQqMnC4EkEC8qD4JlxlSNfGVYHpOw8rigyqBReX6LCFW870fnA+2dU2SFCKwyYh6F6mJImHSas+gL2tscw97bzo/LZLw/mnx3ahK6dQBNX7cszkyDf/F2y6oGVIwSd4mTkRLjTonRjt7lXbipWt46y19fC0ZtBCKzo6NjEydOlPM5YJCd2frApxkgH256oksZavSjI38fRfPcI7RM5T8dfTP+0HryjY20YX06YalJRhN4kML6NkyQxINEArtq3JfiZ/Jo2CMMEdqIavfRlIXOZaYC8lPgrPT7pz8abFV/Tlu+6UT06+qXnDfg80TYezQA2LqvfL9bfoOCrBu/qUT9ywoIqMnNbUAmsEwBkTEpK7SWtUC2zEf5j9y0cmqNHNYrkqbUOVCMSpKggq/hKURJQOckplOifHKpZ+F6eLEpB2vXOSOlMu7i9uYmJdhpW7cF9ZIggAt9TXObiPPiWyv+t82SbzqUkPUkjXW7xi7WLho95uyNpHpDimGrnBNYQVpcyZ3imFymxtUQbdxgN2AsYWBzCCXwnR5ReSQo4Y4roBdATaCkPH6Kp6JGva473bA321UZ63bNVYhSG9vsNM8PJDQeVWJKH2L629xJRi8dgU6gunBvWTDjVA4XNJYIoRN58YncyRBZ4pWbgxzhyvvNxg76d1JC+rPZfcpSb0Qoyp3bnxNBtwdyyxpwpsn/UTYQXUE+UoHvqyFEgt+77YL061wkp3Kpt29eL/xzYXwnVUOPEJKhvKQ898CKRSevsYG3eYeWRTOQaf/SPGQ046Sql43Hk0Y5V6F+4OARkr9lPK9xTJ3GRMlwURJZlsSailhxEpZPN/Zko1H1oXFkYnTYt76NlYDSVohG6veyLBdVU5nIjQztDwc+9Ne2AtF3KXsdSmQ/H3tHty/iSCl8oP1FEyMQvLSZI+S3qVTw+ijilrK1jqn//n2GszWQhjLSm5yp2Qqc0mNl/rEfoeV/OS4ZvucGZCw1w5x93CtUfnrzpa3/SalOhHkt7668HdMxtTuXKQLgbJFvekPFn75HNxbu+5wa0luobu5gL3RF4vk4gZtJGu3VOOuJGq5+dqD5ssWPbDzk/+E9G9gy533AD1suL/Ljk1P5T71HB8etH+i6H2r15fmrRMEsYHAeZ1ecpwKaBKBu16irMrMQMD6cc2ZLmYLUwSvGtP9tsa3xTY6zL0HCcAt5XciYHFx2/tM0+TPrrzmbef02BTvha5YN+myOI37vkQnoZBuIaGhN6GUKXFtUS2ufmOZjZoV1JMRXg1UHQ3vv2yLUPGYnn+wt80ZiN6WhP2T9ejSH+XRJcGu1E9I4XI+l/0Uka2zxYmZSbsDADErd2nhRgdmd0Ludt7F3c7h/WE7rNWCir2S9K5/tQrnFNFq0r21OSsdQndZ0LsO9p0soUwGhtlk09uNvGHOFviCZGYEN+H/PB9eozx4cgq1ZZABoSXnEAcoOo86g/3yZ4j/DAhb/0jigSZ3YdkxIDQCgSMlvKzAHTDa/zbLFIo0FBIOpHb4bhEVOtH35FRv3lU/nZziCjrPu0Aob65itxyQh5cUhoF0QTJhvYCmTBOT53BWgm8TWSrfsYmsa+CDORQDgaGvQb4uvHk2i94Jwud4uKKG9Y2ITkdf19uGti4MkIAoDL11LYY6Z4hK/ih940AZuxxs/3E0cxGtEpVxXr8Ryv16IxrMzM0p3pQ8bK9TgAusv81E8DaTxNvHee+TdLXvtuPeDXLzMVX8J2UQA0ItpAj4A/cqiDKpqR1TA3j4IIqqgWlOqv0BNjWtzkOzRljJjCt5yDUdJE5lJ4sTyKsyTpWE8QJrVHFG9+gHw4OdRz841mlSE/zdJZzD8jiEMz/NWfHtFkQwiCRyUPAAPohNfYVDV1b8knMjSeTBt/vuR72FbMc/hQS05qo/WuA8mPlNLobSssDr3sBuNLsq9Xvfc2+Cy5uNZ8vc1yiM9bHqqEPLtlIyokppD4gl6L3E0Jn2pYEfZHNe/56F25VrJiASCmOlDo7521loWXNc2lqoIIj/ASX1Xb4oxCIIhvkjDMYfj9kNRE6FYz8M9WTAdprgfQDrJ/4LSFetqCC9fUj3WnJIiS2C2p5Y10KMHq6xGuF9ou9WueDYtJ0w+Aijm3A/m6PoUeeDHKLWfdP49/DpwX7Z2PTbwvR6oxC9HF2y1FjLb3xO5izSChBjm7WIBJuXN00FVGsi2Lu3iRABGhYQ4iM+SrAvyhXkCDGWFPqzBbbzCWOBshePku20CgNGL7OWrX0z/nXSvnmNUpjUxJxg9fpT2W2aR6kAb0LZc5EGZ4HdCz1csrzYW5RYjArRILGurCyF+vIq90nfu4EZYY3lh+RtcoGU5MkQ9LlRlAQtrQ4na88ad8tvOnvxNZPgE0lBJEnnVS/L3oTmfF0sYU1+Q3SBzzlQAVOAcLlqb3gIrko22KyWdh7WUe5SSPgD2t57A0Ft/NAisB2O9LiK9+5WbhI+HLUPICrdHcme/mRqbDTnZKen6WNEGb++aLalwZlaqhcYIxrXggUOqyFpPhzsxu5vGdxWwc63nE8+HPrtxx8OzHz8pnbpdHmL9vfI+4OXh2TKN514LPYL5zfZ/GiuwACrlo1r364OgCFppDcZybcfyJK66HQgjn1tGQoJxZRThXgQF/FWuIj/Y7jw5JTkRfK+ABuKfonGXPJoAYd6EKkmFAabcdMyKMCCOpzbgbX5Fr0A/EjgEqNOv/ft87o7BUFvOnJIRP1vm0TvsPk8f1uliGicoN7oSBERFoj3Tsh1PxLiCgm5AD/0JfyBHhOOTDh9+bHxscK+BKDJ+wMgflpvZ71X/2oblGtwwz4tSa55MU/FrZF8hyAvSSwRqfHtk7ni2GQ+WyBFLL14xOKP7AfQHyIVnsBtpocqiCprNkQ64IOgNpujjG8aRcZ3kjpUjmnUkeIrLl7Tv6mqLg3+RDhLSBUYq1ZiGvxww8ZKTnNGLsAYUK+hSIn/I0hpImIdY1JBO2YSDgkbi9tGnzyN1Q/73y14R1ClYKWCgJF9c4HGwUFvDp3wYw86EuLz1dx52RVC58ODry6Wo845ibx6YNW0XoSHr1sBniJBNhVaZqVi3r5i4WCplTPENc+6lexR9SyTzKCfBYtNbQ15sUCuN9Jv8UpnJIavPMXdL6+BQJZWjc9nOYtun85B9nmMP19qb9SQs69MBStMjFxCRAzVzkyY89d39F334FDnweOqwsFaPbbGXONjR52JzknE7Pt+8y4aBwx1cveAsFG3kBJkDRw3HqBKv1cZuVL3LNkNCjz80XTKIlaSKi09ALbAtpXVxsBUDWJMl85ZzoPQuAj/lR/LyU88TWa/7JSf/zzYw1k0dKIiYn2HiW38CgvF3eEKa2/KCJAgmwF74n3DQzrHk55weyAdWfPFEZDk30zYUn715T52xXVGC5e+96tCeF33Ln/U1d+6qhq2Wo3Ild7BoU6VGqMuDKjaebR7aCqabyqWNyfMERW1LpcHr2enOAXCQpguo5XyKj81MJxKNpnBkERfdf3F7BUUzue17AgLGPmbfDn2BFRSuW//gJ6mpUdzDGlPGkG/JXkJo26lyjg2mwhSA8UJi6qAW0qkrc0DHStRe24cYoenj9YVYvn4vIi9ZAYqGm4DKRA6iBjXsJVGhCRfl3D6nNSjo78JXdmeRYEHh4pxfkoZ5qYve07y5LjRPw2xKUNfw3oHpLc259UfHFIbIcqJBoBs8EuJkaRccCTUihop4Oqevrzmku+yeVJJQOSRTWCQNcMO+7oFIes6Fz9MjE+cys/QP2ezXswZNcrEGFyl7G0BkqImfjcFEaaOWW3wv5udtBPpdjZuyl4jk0AgCBloXi55J2oP0rRPwBukeYKvDQNH3mab7sZUIlY3LGvr0rQ6i/wjhdp0v4ko/fTjePYP0mahj2yFc6c7f/oxpBNfvCvuFLjlVchWo5uId6lfYTHj8IVl3r6dXyZYNcpVMuq2VmENXfrcUypAUMcBYKiEcxa+WyUE/mWV/voTqQQ3wWvfA8Uzn57KZ8dHRrOnaA0Gxb/6dfuvx6YAzPoCybKVe4j17y4sEIm6vFojK9SdfHEfCNY5lLNkVRDouCOGqkzgnDC2BMiFWN7G5hKyjJvcepmN6Yz6DW9L89T2xJ9vGwuNmWqzVjecg8kYQR8eLcEXnYuIJOiJ8lwVwPB29eWJ3jax4E6Kdzc31KYXWUs6l0rj0E3FYsQ5XbEYo1qvBObt52ysrni7hQzRkmCAlT/fzJ94UiWZK1/g+fJG0p1Neo13O8JMM5/qPtLFU7/PforjNUes5rfHh2z8zlXc0+OvLvz4csvLkB9yDo9MTRQn2VT4jfeE12NbQ3u+2ni2RBZeGc7UXMXOXJYOJ/xm8WO/ucwb/+tLja077k8v/u8l59XcCv33tftJ50/bkYh/o0ClmTN1qC0j9xOpP0FrYzJQEKBQjbMI3d9+roRtfX278fWmGvHTNng50rruRdqnJeJSiMZ98TLqs/TMS8RikTd1HTrJd/ff45nuGHPzli7yFtVCv3TF0/jFaBhcSsolSxbT1e5YLEh00rwBIGI1y4CTyJ1sYfI7tE1CymSprKvT/UGpsaImJaISP23hJAXGGGsSRlrJvIh1ysW/Bi5c+bJ0evyjj/7tnfZ34iVFQCVBJf/O2OT9rPEiuTXNxy8MfEBkeGlODgLgZBoiZsN5UeenDWdyctwunC2oUUe9pznu0YnfF87gmzN8buzMdGQ/Ksd0zza1eIpgpOWYNO4xtFbRzeclCZ0MIaXAudsih0qbejg17pe5E+A10+ma1uItMqLzYOarJMTZ3rlYgW64WHltTDTgzIiHw0D0tNOGO4lOi9IyXXbt41Ji3qhccZId3VIIYiz7ro4EX+ntH3R61K9sF8cT3vYYNluOuamOpDOp2kPy9gua5sfM1+Nokq+/lV00E7OyIRS2SwYQJd4WQB6AVIEA9SVNLaVRjdsSvbGDaY4/ENNKPV/2D2PZPHpBZse8+DlULUgf8sfuEOTih6MyBt0faYwhK/snrg8SN2k/xGS337j9AMeloin+SoUdZm77o5H9bMnlN0RUWqI/k0KnjD5mayVZX597+TxN/zq8EA4j84EsrfsOeT1W7WW3ICP9ahU4Ym+aew3Bx/0gJ56zBUrVqkgbQ7n/PZOdnigCXty/ehPkuLP5ObGrCfflitMcUJrfDAUSVtvT09HzC0cyw33PZABxMdzTqnTDEBrCjN6RKZXkj9WAyHwDXUNbqh516gIDv+S9pSRYkq7WQJSJxwQoSrmo5EYgbIuTQeSjc5C7Vs7PktuvLnmdKyGdhMr2Q0US1pMXucmXz1MkkNRXLSy4a6qASiq5ucVR7YKrWhbr++BtYS9k/bZKmiR92Ks3d7lN0arVj6rxfFU6XVoZ6RBZRovsKYxsvEqFzxcVlPPE49KhINC8RGp94tLfINi4Rn5MZJp+0wTjxqyWpcbSvv69qr67tewmLajZKpKLhqWAeo2DDWYfGhwkRyPs1Jat+IRfdXqRHMFyyQrtyOntaK65WSJs2Depb09nCdylokr0ENoqZQtn8znve9tnRHvvth368EM5ySt4Bk60Hccshx/spZODTQ9JPmtoo+kgG4536/YJsl9mqhXXV53g8Tq69QIowVhIH0c/NOdfNc1Rpvia07B8Cb2cuRtyZph3Gg+rUGloif3psDn6TDiZoDY2ogqaCnpyPJNXdh08AspAcrbVxKwjzFqi4j680/qt7+0pBSAVctqOnmMLLJhYWHPK1oY+BcIrHK5uOiGtBpohpWgtZDZh5ObP2vRNJLz2dR8zCAKm+eibvQBjU30QXeB3f0NsXW25oXurAkzNB+qINkYXFyvAZEErZIqvh5YFJn1CDqcsfIU2HXxiR/hEXg+xwDk00ZbQgmJ4Wm06GqZevsVO9rVtC5bBc2eQ/hk8Qoag553fEsqI6vgN/xksMkFzFIf/XBPd+wjPS8d+AflsHUjy8rk5jySwDU8ay8sZ9F6daH53ImofF9H67fxG9X7fK1u9Kxl8V7taqDkwofXL6PG8E6xuu3/Tjg76X+Z7RUvO3fu4GO+cGHsSHrGqXTmwDNP0/ljZPzO7B74GRejLfG0VmWG9wwXI7H3Gqde+ludSjfaoWTP53hloFK/m0OpBEAXmuAmxkpokjL/HPDrKm/yHjT1hEeiXFt0LGrpljiqG0D3LTRZkUPBrZFqZtCYX5vaa1fVKI1Xl+0REPrGtaBKnrBRMrCKEusLX4ju0y8uz8TVd09sCrY6gCMhLX7+2u6Sr19fqXyx467H7d3nQd9GHTVqvRcLF5Z7zv/fEmrx9/lWLybFJUJb2c+xHNTeJt+fLGebNc25U5g45/cdxxhz38+7n1t79x5CD2i+dwNRivIbqrRZit4eXczysqTb3s7ea7nPKfmDCVhZfE4koUJuOdmqK/jbvLaZpd32XoIvfGQ5trG5YwIuz+A1YPfNA033/fE3Pveb5jobNt51Vht1/3D1oT9dH57bs8hR+bZabTpb/4iMInmXl/u7dOT4E1HSXtKYsMwzOyPTWU7DcV187aaFY0T3ZVCEphIY+Ya/pQJc9uuExY5mOfWgTp600/xhrAk3d4CxjWzLsJ9/LutIGjn6NSPe32XAXpAkkpoGXnkeYmKj6bLGmdmrI7hdpc6+phyAAdV92nXSbMcuObAWY4KysxnWQf4YS+OS0F1Y3Na6ei5qLIfe36r7WSmz7jxqKWrqQ+4CZI2RedzZQqA8QPKqIk4AfV8gxjoQbhoHZcPcesc18T5RO6bJZpJ8d8NFCWo2F9FdpQcJeqzczBQILZ0d3cmp0IAveiyh47Tz4DX5r1NdcLdDnRSfMPm41j6YuJjIp7F6rLU7soweS8/VT7Y6lTrAfiG5A5aVV2H1Rwm26yaYTK70maj5/X7kTFb9LYKlM7nBmAU6mLGdTrsEUDfZia0E5dkcuay5a/OzVc6tFiy0iIxtVIX3SFOuHzjBMAtgTs2i75QrnLMG0vhFOwLIREiAcfnagBZKil5ZMYKQg9zTSXayMY6raFnlHTKMZEQwXyS3c8HmnuknRhtdVil1KFUD0y2yvlUNzGxeNP9N9xG4YEohOeg0cmluUmNYMe/R24NYlD/wSu2k+gV4jan4tnio7OLL1ZnAZ7OACXVOWLexn+sQjnPEJ3OpOLPpwY46P+fOO5fyJVWTb+uFqFxE3TVugygXJ/sju41AQ6fiyVQrM+wuBgnxNi/udYs70DWjuJaEgu59K8UCNP0DJheMoIZf27WpTWXJAueM3PTeIc9c0Q9DF+2GA1EnIUWX/WamuYpZcbupQoFsJeEWDkiCqOgtEuCjZmvGG7umgcuNEicirGMw8u2bxEpho3J6o7j9wr7bzZMNzZszMNh0vcVf4Bm9CMrtvEuyptHj9uebDVpoq1xXhqZ1WfagOb2KzXiUD3z5WxVeIblnPnqF/sVKfqzpywox3Lo/il6YM+o2WLq3Pg2oxa852f/lcH4sle1Hrlfq32/a+8Eb4mUBW2ZTnIja7WSFTfo0z3uSohMw+4Kn4nSovIQ91lPNrVmav1IAyD90psweyEVaW0MpDafL5mqbW3uT2BTyo4NzsDql646K+td1Yuo0zOULmFtaov2miIaRrV9VrqvXyhvaoe7cOXtPk6AHIatiiM9M3Wrr/Vjk4LWO5sXUn4rk5+56pd5idIVLuR+jV42/4jzKySZI9GzPRkAL98LlrzR5Et1dHIxMl+cLUFt4ci7cZg4UAnP5vJGl0Dx73+XUtbAZRzoQNnslGuJoKWUfOtwyIztvfQ4oHp+tZs7QgT/6/ftLeMU0Ro11aTK/pWCSrdEwxGFrOoFSFi1D2rvaS8CFI2ALyT086f1q3w7+B+i/LnjcaHyfW1W54YRYsSFVoWT6EKXNuLnzUzvG+6p7lmHFfYSSLOrtyuUW9sakLls1JpZ/J9dU9wvyBdl95bsis7Um/vlzX9tlDimyD9am+masqzLtz5KdXsPOy8LnPeg3OrKmHgBa/+vFMhzxLXcqJWODaM6tFB79f0Q6LfulX6B8Fk3b99s76qm5gqFol6GxuJmVVQ+Uj5aYJWpSsCVm3K5xfcfGDXR3IKYG+IkRdS7JB1s9ai5n4vB96QUtzNYD5gCxrjXKdOaC28SxpxI6xXxZIObUpXfZQY0qorcLpDZFbZW0jSBn76+KE/gYiyi/09/SY9R2XYsunZa/ayZCF29zBg6upkNK6HCii8xsvTXGEprmR6aI2KAMRhJpjKjfcsHJsbpkGq/K3jt2F+AVsr6fVQKzeDs3Xv6nxRqzd7sMfSAtMMkikvgVjj0LT+pxHZPtSSq8R/M3T8BEkaRxuYWSBQAVbre4lf54XAWP6mmybOcbtMx+VDRoWbAhOw+8hBTHg6xWtaiZF5+9nVn2J1/mUPmsoMJc+P9g1X3rJ4GrjrcybUjIX28BZdn29gCKh1YWe99SisWfz3m3QhA8v/rPjanrHQWrgfCazr2QvzGfSB4la9VhefWWLPZKJ4vS5ic7JbDGLoMTuVw9a7Oq0mHl76O6OLsZrPf1mc9+Y+r5aslDT3h3PTQem22J6XhWdEobhtW1Wbpg6M2PjtaWOyt/fRzFb3+Hh1kRtna9mz5bgGm+eLtO1qpdamG3MVx3fQWy+g+pYeXy94PUYtwsFrQBaubp7aSXA+E0+c2jdmUmy8oqO3AFOpvbS3gcjyo82pODb5vbtbfe+NQiQmlIqLsN9uMILWRJvJlDhhmdxXZuXhtVUdaXDdDdf67+GL9Lscpmk/d68XpSy70Dszh6ubqtZA/7c9HAhMGtxbhdmm/3ZEJdgbwQhQMAFAyx3/bVwehNDVwta7i4AjmgHnHAOp/s8A96RsLr78bnTa5uWkWYK+0wAF7WyL4LWi+fr+uvQtIcgTrYdg+FEDlvlBsrAiAxmyXRlgtio0P9V2tdeFW1SGQYj4s8XmmklMLNAOZWaqSkKs2pX9nql/bY5+6SrzQ1fEZZSzFFf2ZLqm/kNc4YqMHrcGrT+oiA1YWI2tiHe6mU8s2xuih5YfHh7zZQ1NitWd/duRXcZj3j7JyoiGyw/kh3aF04ShVKpmKOKScI5NZDTE1yMBOn/6wVF1gKktIgm7atpsuYeutlhp5GHzBJs6Ev5Tr18nkbycn3lBTFnp/AoI9aXfG5Or6ULta8Af9ziZRKVeTY4ttJsDVpldEZNAQUe7Pk4l9dE9IJVPMZGCZbQWIed96PPtLQSMpHGsNQNEosQ5lxkwxVAXCRiyXCvTEgV00htELjAXzWkk77ZrH9tJlOLNamY9T7TlLQX6K8EcvR+qA1/z6bh2idd+aLmziU7LfKZm6V8oPZFTd2nVK0Trc1sQ4tVpOzFlFzAEEtGm0tP8NBWtTUiiVH9AVupqZBDjE0+08IrXOGyEZvsPiYx1Hbowz+1jY2iXC13Klsgayh//lTh1ATvbHGvrUP0fwjJKwsodRyg/yIdB3CNdLJcQ6e1SKn5ktzmH6ouaqfd3zj7eF/8nZKX7Yuyg+mx6XyOT7bDY8i+4SaD/B4X5cbV5XhIIi9HDatlEJX07M4WpughBw7ox0SdeCqW0OUNTMXqmfRLMp7Sv3hbRPEW+cKyU6s164EDHxVezf7ZoTdJ4oKks+C0cVA27+0dOnBAFx8l7AQ+hzWClx5EVEoCM5j2/sbvTv3po4+mc3+Y/lPuzJnPPnsjInvGmMUavL9HC1Ers1LvN9RqKICysu7V8UlfgvY9r8nMHgtm4JEptI29K9fYivoA+ENYrOPEOxwbrm8kJv8t+QZ+dHB2PZZNl97Y4+DfOG5bfMxOOUrSZ91z2fyZ9jNj+XxuNGKl9cnB5R4DNG5fQcBh54cb3KnJl8UdaG+LiSZ4ogbNmGhKJhpvOVEFvoQOeEoKkxxbjWkdUM1E2g2cufJtMjsGheQUc5MzeaQlREAQpmRMBX9lJ5rXBYuqHJazrhMCAjRH7rNX7/BZtJmFR3KnRvw8XF8nNUZIXwUvHskZBq0/W1IMekTzceCS3NY8/P+Xl82j3CM5ObGM3+ce+cf52X5U1Onu6dGMy66Heiz9EIv/Ezi6mSdI5uvCm63V3bk1xWA+1jiSc9w34lP/lnAS9I8QXCCNmMc2V4VJzsWBA28kpiyyPHCg2XnX1CJh4SaiP2LPwCG6j8s05MFVdaoa0/sKF8sjTlm9r7oSNyeDiFGAiU36JwY1OL9av345lJTVFk3zOVsmVfeuJYo8siZxgKMlT8E9J9P6DLlX0xZtm2hlST7trN/AOaSgYNMyprS7uACWpbk+rJV686UjxdIxRdhWc6JS/dmc9QU+01pJAh0ljtSUEKkpsYze2L1SRY02CekSWrNdmi0hLmITupmZ3/1GYyCx4mHG+bojITR90GkOClkk7wVnyXw/JqdN5fnPkSL/OR7xWufowAVHeLzXuCqNRHVQUrlHfF4L8g+b3q97SUrR9KXLzbxBNu0z3YKKY+mqgxXzg7QD+R7pcuQu1uc3bP7wZbSoRjPS50Ht3kg3e3mSzl3mjmLCSQoaTHtCmCEGpJffLMaQFTda32g2lbXhyK9z3nYODkX8vYgYhV68lMBYtYxIT9uoJoJSfmyvTTw7tSg83luSHfnC0w8c8PCBn02pbv3ZHXVQIPr/+iERGuExm/7M6moHR2bSqG2SG6N6NtWvlnGYiy+3HUbFg93L3yIgi4Pr+Slr/rCviWc19Zn3BVIMY6PeXKLbp1QObxh/0//7j5f6iWP7iXH7j5V252uNCvHl/CZL8LVSf2K4NDTc79ml3hHc6sTtyfeyrNnE7mJNde9JSUoNSqZoSz2AyUcfuc4k5HuyPDJiM7pXzuCYc9eV6UeGk13XoFCOkls/ldosHqyO4HZIdyXR6iLq13Zqc687Qd3ZX5VDkIWJDhfho+DkQKLVwOSbZ+1xMtGl7PBayZX2re4xNHOOOoP0R6UgeAZrWD2Itq20huVIjA4lPGiuTXXFA4uo9GmA0TQJk3MiQJZmw8kwKfa4XHXSGPcgJ2ONxViw8rG8HFqIojoEwKxdeazrZu10+MC5FhVONe+HpHY6nWFOz/LtInmKEWQk+yQv2Dzwnz/OFqkUCTZt+hoeM7HkU59OnTJRBou9hMs7DoicLcmfjgNyuWT/iop//qN/VWzBXg26A/AZ35BjVbAWGKUkuECfbjLTfSzjk4BD4tf5RL2W89XG3DKfE9fkzLGL5cka/yNNT0Vf6k1E5/l57zG6Acpp5/mWNhFVIAGNsR6jbBnW2qNZs0XxOMTlQxE7i3D7BdKV0YoQqVBYvLG1qUutib5ZjDPnIsFj/THSD1AV+x9V999jHSkiX5a5mmHstcoRWzUopBvLwSNmdDWPV9w1T4psOaQ2ifdqfS3h9coQC79JQypzjTubjtXZD4slgQIDBNbHccyk101Mymm5xgsV8dFpRWG9gj/ZOJaDplof1674j5haR+Msq8GTGdDXPoOK8X1wSHltHPqqHTgQNR1BRF2VtdghPXpwyNqUi6hy8Pr1O2EKDPvTxFa5RJjeGh5IdBzoS5T66A99FmYhpdD49oJmC7EINM80vtokxJQklbTUuLNs8wu2tolF+hKOPEJbE55XYnEG3eyK7cGI6KNvnIEqsQLJdtDtdeHMSrKx3jTWm+MEqqjqxRrMTXr5HB17l16IZacOoOgUAUy/mfznxtUt5QYEOwh6bMOb9mz9qCxaENWrm1XVkbozjjavMg23/uVzjl3iGLLtCJm7N+8ZO9F3WIRXq+O+ocIlvQOf/Vt71FHfBj47lbS+Dg3bPx6nL2/w4//s7DNNCjf/xZFTpwzf9LVYWdJaEi9fznelq4SUiD72MuHdxb1vlwILGsgO9k1/5q0oO9j/2RsKKKrLjNef2Ix6b/CzafXxyMxnb0QdC76KC0h0mZlrKEhitT67zZ8mjt2slQjxxcef/T8=";

let __V7_CACHE = null;
function loadV7Data() {
  if (__V7_CACHE) return __V7_CACHE;
  const bin = Uint8Array.from(atob(__V7_DATA_B64), c => c.charCodeAt(0));
  const raw = JSON.parse(new TextDecoder().decode(__v7Inflate(bin)));

  const byZ = new Map(), bySym = new Map(), bySymLo = new Map(), byKo = new Map(), byEn = new Map();
  for (const el of raw.E) {
    byZ.set(el[0], el);
    bySym.set(el[1], el);
    bySymLo.set(el[1].toLowerCase(), el);
    byKo.set(el[2], el);
    byEn.set(el[3].toLowerCase(), el);
  }

  const KO_ALIAS = {
    "소듐":"Na","나트륨":"Na","포타슘":"K","칼륨":"K","불소":"F","플루오르":"F",
    "브롬":"Br","요오드":"I","유황":"S","크롬":"Cr","망간":"Mn","티타늄":"Ti",
    "게르마늄":"Ge","몰리브덴":"Mo","실리콘":"Si","백금":"Pt","알루미늄":"Al",
    "니오븀":"Nb","탄탈":"Ta","옥소":"I","탄소":"C","수소":"H","산소":"O","질소":"N","황":"S","인":"P","염소":"Cl","붕소":"B","규소":"Si"
  };
  for (const [k, sym] of Object.entries(KO_ALIAS)) {
    if (!byKo.has(k) && bySym.has(sym)) byKo.set(k, bySym.get(sym));
  }

  const nodes = {};
  const nodeList = [];
  for (const [id, n] of Object.entries(raw.N)) {
    const obj = { id, ...n, re: new RegExp(n.pat, 'i') };
    nodes[id] = obj;
    nodeList.push(obj);
  }

  const adj = new Map();
  const revAdj = new Map();
  for (const id of Object.keys(nodes)) { adj.set(id, []); revAdj.set(id, []); }
  for (const [u, v, sign, w, why] of raw.G) {
    if (!nodes[u] || !nodes[v]) continue;
    adj.get(u).push({ from: u, to: v, sign, w, why });
    revAdj.get(v).push({ from: u, to: v, sign, w, why });
  }

  const competing = raw.C.map(c => ({ ...c, re: new RegExp(c.re, 'i') }));

  __V7_CACHE = { raw, byZ, bySym, bySymLo, byKo, byEn, nodes, nodeList, adj, revAdj, competing };
  return __V7_CACHE;
}

const OFF_TOPIC_RE = /날씨|주가|주식|비트코인|로또|김치찌개|레시피|맛집|요리|프로야구|월드컵|축구|야구|농구|영화|드라마|노래|유튜브|쇼츠|인스타|틱톡|넷플릭스|대통령|헌법|부동산|양도소득세|파이썬|자바스크립트|퀵소트|아이폰|숙면|불면증|다이어트|수도(?:가|는)|capital of|recipe|weather|bitcoin/i;
const FAKE_HYPHEN_RE = /([가-힣]{2,7}-[가-힣]{2,7})\s*(?:반응|상수|법칙|효과|규칙|원리|촉매|시약|방정식)/;
const KNOWN_HYPHEN_RE = /^(?:딜스-알더|프리델-크래프츠|브뢴스테드-로리|헨더슨-하셀바흐|우드워드-호프만|반데르발스|클레멘센|볼프-키슈너|가터만-코흐|콜베-슈미트|마르코프니코프|반-마르코프니코프|시그마-파이|산-염기|산화-환원|쌍극자-쌍극자|수소붕소화-산화|옥시수은화-환원|스핀-스핀|이온-이온)$/;

const ORG_ROLES = {
  H:"유기분자 기본 결합(1결합), 산·염기 양성자(H⁺), 수소화 환원",
  B:"빈 2p 오비탈 루이스 산(BH₃ 하이드로붕소화, BF₃ 촉매)",
  C:"유기화학 뼈대(4결합, sp³/sp²/sp 혼성, 긴 사슬·고리·방향족)",
  N:"비공유쌍 1쌍(3결합), 아민·아마이드·이민·나이트릴·핵산 염기",
  O:"비공유쌍 2쌍(2결합), 알코올·에터·카보닐(C=O)·카복실산",
  F:"최대 전기음성도(3.98), 강한 −I 전자끌개(−CF₃)",
  Na:"알칼리 금속(+1), NaOH·NaOEt·NaBH₄·NaH 짝양이온",
  Mg:"그리냐르 시약(R–MgBr) 형성, 탄소 친핵체 생성",
  Al:"AlCl₃(프리델-크래프츠 루이스 산), LiAlH₄(강환원제)",
  Si:"TMS/TBS 알코올 실릴 보호기",
  P:"위티그 시약(Ph₃P=CR₂), PBr₃, 확장 옥텟(3주기)",
  S:"티올(−SH)·설파이드·DMSO·토실레이트(−OTs)·이황화결합, 확장 옥텟(3주기)",
  Cl:"이탈기(C–Cl)·산염화물(RCOCl), MS M+2 피크 3:1",
  Br:"우수 이탈기(C–Br), 라디칼 브로민화, MS M+2 피크 1:1",
  I:"최고 할로젠 이탈기(I⁻), 양성자성 용매 강친핵체",
  Pd:"촉매 수소화(Pd/C), 스즈키·헤크 교차짝지음 촉매",
  Cr:"PCC·Jones 시약(CrO₃/H₂SO₄) 알코올 산화제"
};

const ELEM_PROP_RE = /(원자\s*량|원자\s*질량|질량수|atomic\s*(?:mass|weight)|원자\s*번호|양성자\s*수|atomic\s*number|원소\s*기호|원소\s*이름|원자가\s*전자|최외각\s*전자|valence\s*electron|전기\s*음성도|electronegativ|이온화\s*에너지|ionization\s*energy|원자\s*반지름|원자\s*크기|atomic\s*radius|전자\s*배치|오비탈\s*배치|electron\s*config|홀전자|상자기성|반자기성|몇\s*족|몇\s*주기|주기\s*와\s*족|결합\s*(?:수|몇\s*개)|비공유\s*전자쌍\s*몇|금속|비금속|준금속)/i;
const ORBITAL_COLLISION_RE = /(?:^|\s)[spdf]\s*(?:오비탈|궤도|부껍질|성격|비율|결합|블록)|(?:R\s*\/\s*S|E\s*\/\s*Z|\b[RS]\s*배치|\b[RS]\s*배열|\bSN[12]\b|\bE[12]\b|\bsp[23]?\b)/i;

const AUFBAU = [[1,"s",2],[2,"s",2],[2,"p",6],[3,"s",2],[3,"p",6],[4,"s",2],[3,"d",10],[4,"p",6],[5,"s",2],[4,"d",10],[5,"p",6],[6,"s",2],[4,"f",14],[5,"d",10],[6,"p",6],[7,"s",2],[5,"f",14],[6,"d",10],[7,"p",6]];
const AUFBAU_EX = {
  24:{"4s":1,"3d":5}, 29:{"4s":1,"3d":10}, 41:{"5s":1,"4d":4}, 42:{"5s":1,"4d":5},
  44:{"5s":1,"4d":7}, 45:{"5s":1,"4d":8}, 46:{"5s":0,"4d":10}, 47:{"5s":1,"4d":10},
  57:{"4f":0,"5d":1}, 58:{"4f":1,"5d":1}, 64:{"4f":7,"5d":1}, 78:{"6s":1,"5d":9}, 79:{"6s":1,"5d":10}
};
const NOBLE = [[86,"Rn"],[54,"Xe"],[36,"Kr"],[18,"Ar"],[10,"Ne"],[2,"He"]];
const SUP = {0:"⁰",1:"¹",2:"²",3:"³",4:"⁴",5:"⁵",6:"⁶",7:"⁷",8:"⁸",9:"⁹"};
const toSup = n => String(n).split("").map(c => SUP[c] || c).join("");

function electronConfig(Z, charge = 0) {
  const cnt = {};
  let rem = Z;
  for (const [n, l, cap] of AUFBAU) {
    if (rem <= 0) break;
    const take = Math.min(rem, cap);
    cnt[`${n}${l}`] = take;
    rem -= take;
  }
  let isEx = false;
  if (AUFBAU_EX[Z]) {
    isEx = true;
    for (const [k, v] of Object.entries(AUFBAU_EX[Z])) {
      if (v === 0) delete cnt[k]; else cnt[k] = v;
    }
  }
  if (charge > 0) {
    let drop = charge;
    const ord = Object.keys(cnt).sort((a, b) => {
      const na = parseInt(a, 10), nb = parseInt(b, 10);
      if (nb !== na) return nb - na;
      const m = { s:0, p:1, d:2, f:3 };
      return m[b.slice(-1)] - m[a.slice(-1)];
    });
    for (const k of ord) {
      if (drop <= 0) break;
      const take = Math.min(cnt[k], drop);
      cnt[k] -= take; drop -= take;
      if (cnt[k] === 0) delete cnt[k];
    }
  } else if (charge < 0) {
    let add = -charge;
    for (const [n, l, cap] of AUFBAU) {
      if (add <= 0) break;
      const k = `${n}${l}`;
      const cur = cnt[k] || 0;
      if (cur < cap) {
        const take = Math.min(cap - cur, add);
        cnt[k] = cur + take; add -= take;
      }
    }
  }
  const keys = AUFBAU.map(([n, l]) => `${n}${l}`).filter(k => cnt[k] > 0);
  const full = keys.map(k => `${k}${toSup(cnt[k])}`).join(" ");
  let abbrev = full;
  const eTotal = Z - charge;
  for (const [nz, nsym] of NOBLE) {
    if (eTotal > nz) {
      const nc = electronConfig(nz, 0).cnt;
      if (Object.entries(nc).every(([k, v]) => (cnt[k] || 0) >= v)) {
        abbrev = `[${nsym}] ` + keys.map(k => [k, cnt[k] - (nc[k] || 0)]).filter(([,v]) => v > 0).map(([k, v]) => `${k}${toSup(v)}`).join(" ");
        break;
      }
    }
  }
  const capMap = { s:2, p:6, d:10, f:14 };
  let unpaired = 0;
  for (const k of keys) {
    const cap = capMap[k.slice(-1)], half = cap / 2, v = cnt[k];
    unpaired += v <= half ? v : cap - v;
  }
  return { cnt, full, abbrev, unpaired, isEx, eTotal };
}

function elemMeta(el) {
  const [Z, sym, ko, en, mass, grp, per, eneg, rad, ie1] = el;
  const ve = sym === "He" ? 2 : grp <= 2 ? grp : grp >= 13 ? grp - 10 : null;
  const bonds = sym === "H" ? 1 : sym === "He" || grp === 18 ? 0 : grp === 1 || grp === 17 ? 1 : grp === 2 || grp === 16 ? 2 : grp === 13 || grp === 15 ? 3 : grp === 14 ? 4 : null;
  const lp = sym === "H" ? 0 : sym === "He" ? 1 : grp === 18 ? 4 : grp === 17 ? 3 : grp === 16 ? 2 : grp === 15 ? 1 : grp === 14 || grp === 13 ? 0 : null;
  const METALLOID = new Set(["B","Si","Ge","As","Sb","Te"]);
  const NONMETAL = new Set(["H","C","N","O","F","P","S","Cl","Se","Br","I","He","Ne","Ar","Kr","Xe","Rn","Og"]);
  const cls = grp === 18 ? "비활성 기체(18족)" : grp === 17 ? "할로젠(비금속, 17족)" : grp === 1 && Z > 1 ? "알칼리 금속(1족)" : grp === 2 ? "알칼리 토금속(2족)" : METALLOID.has(sym) ? "준금속" : NONMETAL.has(sym) ? "비금속" : (grp >= 3 && grp <= 12) ? "전이금속" : "전형 금속";
  return { Z, sym, ko, en, mass, grp, per, eneg, rad, ie1, ve, bonds, lp, cls };
}

function parseFormulaMolarMass(formula, D) {
  let s = String(formula || "").trim().replace(/[₀-₉]/g, c => "₀₁₂₃₄₅₆₇₈₉".indexOf(c));
  if (!s || !/^[A-Za-z0-9()\[\]·•]+$/.test(s)) return null;
  if (s === s.toLowerCase()) {
    const KNOWN_LO = {
      h2o:"H2O", h2so4:"H2SO4", hno3:"HNO3", hcl:"HCl", hbr:"HBr", hi:"HI", hf:"HF",
      naoh:"NaOH", koh:"KOH", nacl:"NaCl", kcl:"KCl", nh3:"NH3", ch4:"CH4", co2:"CO2",
      ch3cooh:"CH3COOH", c2h5oh:"C2H5OH", ch3oh:"CH3OH", c6h6:"C6H6", c6h12o6:"C6H12O6",
      nahco3:"NaHCO3", caco3:"CaCO3", h3po4:"H3PO4", h2o2:"H2O2", kmno4:"KMnO4"
    };
    if (KNOWN_LO[s]) s = KNOWN_LO[s];
    else return null;
  }
  const total = {};
  const add = (el, n) => { total[el] = (total[el] || 0) + n; };
  function walk(str, mult) {
    let i = 0;
    while (i < str.length) {
      if (str[i] === "(" || str[i] === "[") {
        const open = str[i], close = open === "(" ? ")" : "]";
        let depth = 1, j = i + 1;
        while (j < str.length && depth > 0) { if (str[j] === open) depth++; else if (str[j] === close) depth--; j++; }
        if (depth !== 0) return false;
        const inner = str.slice(i + 1, j - 1);
        let k = j; while (k < str.length && /\d/.test(str[k])) k++;
        const m = k > j ? parseInt(str.slice(j, k), 10) : 1;
        if (!walk(inner, mult * m)) return false;
        i = k;
      } else if (/[A-Z]/.test(str[i])) {
        let j = i + 1;
        if (j < str.length && /[a-z]/.test(str[j])) j++;
        const sym = str.slice(i, j);
        if (!D.bySym.has(sym)) return false;
        let k = j; while (k < str.length && /\d/.test(str[k])) k++;
        const m = k > j ? parseInt(str.slice(j, k), 10) : 1;
        add(sym, m * mult);
        i = k;
      } else return false;
    }
    return true;
  }
  for (const part of s.split(/[·•]/)) {
    const pm = part.match(/^(\d+)?(.+)$/);
    if (!pm) return null;
    const coef = pm[1] ? parseInt(pm[1], 10) : 1;
    if (!walk(pm[2], coef)) return null;
  }
  const entries = Object.entries(total);
  if (!entries.length) return null;
  const atomSum = entries.reduce((acc, [, n]) => acc + n, 0);
  if (atomSum < 2) return null;
  let mw = 0;
  const parts = [];
  for (const [sym, n] of entries) {
    const m = D.bySym.get(sym)[4];
    mw += m * n;
    parts.push({ sym, n, sub: m * n, aw: m });
  }
  return { formula: s, mw, parts };
}

function extractElementsV7(q, D) {
  const found = [];
  const seen = new Set();
  const push = (el, charge = 0) => {
    if (!el || seen.has(el[0])) return;
    seen.add(el[0]);
    found.push({ el, charge });
  };

  for (const m of q.matchAll(/(?<![A-Za-z0-9])([A-Z][a-z]?)(\d?)([+-])(?=$|[\s,.)?？!은는이가의])/g)) {
    const el = D.bySym.get(m[1]);
    if (el) {
      const mag = m[2] ? parseInt(m[2], 10) : 1;
      push(el, m[3] === "+" ? mag : -mag);
    }
  }

  const zm = q.match(/(?:원자\s*번호\s*(\d{1,3})\s*번?|(\d{1,3})\s*번\s*원소)/);
  if (zm) {
    const z = parseInt(zm[1] || zm[2], 10);
    if (D.byZ.has(z)) push(D.byZ.get(z));
  }

  if (ELEM_PROP_RE.test(q) && !ORBITAL_COLLISION_RE.test(q)) {
    const compactRe = new RegExp("(?:^|[\\s(,])([A-Za-z]{1,2})(?=(?:의|은|는|이|가|을|를)?\\s*(?:" + ELEM_PROP_RE.source + "))", "gi");
    for (const m of q.matchAll(compactRe)) {
      const tok = m[1];
      if (/^(?:sp|pH|pK|IR|MS|UV|SN|E1|E2|in|on|at|to|is|of|or|by|as)$/i.test(tok)) continue;
      const el = D.bySym.get(tok) || D.bySymLo.get(tok.toLowerCase());
      if (el) push(el);
    }
  }

  const stripped = q.replace(/(?:수소\s*결합|수소화|탄소\s*양이온|탄소\s*음이온|탄소\s*화합물|이산화탄소|일산화탄소|과산화수소|염화수소|탄산[가-힣]*|아세트산|황산|질산|염산|인산|포도당|에탄올|메탄올|비금속|준금속|알칼리\s*금속|전이\s*금속|금속)/g, " ");
  const koKeys = [...D.byKo.keys()].sort((a, b) => b.length - a.length);
  for (const k of koKeys) {
    if (k.length === 1) {
      if (new RegExp(`(?:^|[\\s,(])${k}(?=$|[\\s,.)?？!은는이가의을를과와랑원소기호원자결합])`).test(stripped)) {
        push(D.byKo.get(k));
      }
    } else if (stripped.includes(k)) {
      push(D.byKo.get(k));
    }
  }

  for (const [en, el] of D.byEn.entries()) {
    if (new RegExp(`\\b${en}\\b`, 'i').test(q)) push(el);
  }

  const qNoAcro = q.replace(/\b(?:H2O|CH4|CO2|NH3|NaCl|HCl|HBr|HI|HF|H2SO4|HNO3|NaOH|KOH|pH|pKa|pKb|SN1|SN2|E1|E2|IR|NMR|MS|UV|PCC|LDA|THF|DMSO|DMF|NBS|DMP|ATP|DNA|RNA|sp|sp2|sp3|IHD|BDE|EAS|HOMO|LUMO|VSEPR|IUPAC)\b/gi, " ");
  for (const m of qNoAcro.matchAll(/(?<![A-Za-z0-9])([A-Z][a-z]?)(?![A-Za-z0-9])/g)) {
    const el = D.bySym.get(m[1]);
    if (el) push(el);
  }
  if (!found.length && ELEM_PROP_RE.test(q) && !ORBITAL_COLLISION_RE.test(q)) {
    for (const m of qNoAcro.matchAll(/(?<![A-Za-z0-9])([a-z]{1,2})(?![A-Za-z0-9])/g)) {
      const el = D.bySymLo.get(m[1]);
      if (el) push(el);
    }
  }
  return found;
}

function solveElementAndFormulaV7(q, D) {
  if (/(?:->|→|⇒)/.test(q) && !/결합\s*극성|쌍극자/.test(q)) return null;

  // A. Bond Polarity Calculator
  if (/결합\s*극성|극성\s*결합|쌍극자\s*방향|극성\s*공유|무극성\s*공유|ΔEN|전기\s*음성도\s*차이/i.test(q)) {
    const bm = q.match(/(?<![A-Za-z0-9])([A-Z][a-z]?)\s*[-–—=≡]\s*([A-Z][a-z]?)(?![A-Za-z0-9])/);
    if (bm) {
      const e1 = D.bySym.get(bm[1]), e2 = D.bySym.get(bm[2]);
      if (e1 && e2 && e1[7] != null && e2[7] != null) {
        const diff = Math.abs(e1[7] - e2[7]);
        const cls = diff >= 1.7 ? "이온결합 성격 우세" : diff >= 0.4 ? "극성 공유결합" : "무극성(비극성) 공유결합";
        const hi = e1[7] >= e2[7] ? e1 : e2, lo = e1[7] >= e2[7] ? e2 : e1;
        const dir = diff < 0.05 ? "전기음성도가 같아 전자가 균등하게 공유됩니다." : `전자가 전기음성도가 큰 **${hi[1]}(${hi[7]})** 쪽으로 치우쳐 **${lo[1]}(δ⁺) → ${hi[1]}(δ⁻)** 쌍극자가 형성됩니다.`;
        return {
          answered: true,
          method: "제1원리 결합 극성 계산기 (v7)",
          answer: `**${e1[1]}–${e2[1]} 결합 극성 분석:** **${cls}** (ΔEN = |${e1[7]} − ${e2[7]}| = **${diff.toFixed(2)}**)\n• **쌍극자 방향:** ${dir}\n• **판별 기준:** ΔEN < 0.4 비극성 공유결합, 0.4 ≤ ΔEN < 1.7 극성 공유결합, ΔEN ≥ 1.7 이온결합 성격 우세.`,
          why: [`Pauling 전기음성도(${e1[1]}=${e1[7]}, ${e2[1]}=${e2[7]}) 차이 ΔEN=${diff.toFixed(2)}로 결합 극성과 쌍극자 방향을 도출했습니다.`],
          decisive_cause: `${e1[1]}-${e2[1]} ΔEN=${diff.toFixed(2)} (${cls})`,
          ignored_words: []
        };
      }
    }
  }

  // B. Universal Chemical Formula Molar Mass (compact or spaced)
  if (/(?:분자량|몰\s*질량|화학식량|molar\s*mass|molecular\s*weight)/i.test(q) && !/질소\s*규칙|홀수|질량분석|\bMS\b/i.test(q)) {
    const cleanQ = q.replace(/(?:의|은|는|이|가)?\s*(?:분자량|몰\s*질량|화학식량|molar\s*mass|molecular\s*weight).*/i, "").trim();
    const tokens = [cleanQ, ...(q.match(/[A-Za-z][A-Za-z0-9()\[\]·•₀-₉]{1,30}/g) || [])];
    const KO_FORM = { "물":"H2O","황산":"H2SO4","염산":"HCl","질산":"HNO3","수산화나트륨":"NaOH","수산화칼륨":"KOH","포도당":"C6H12O6","글루코스":"C6H12O6","아세트산":"CH3COOH","에탄올":"C2H5OH","메탄올":"CH3OH","암모니아":"NH3","이산화탄소":"CO2","벤젠":"C6H6","아스피린":"C9H8O4","탄산칼슘":"CaCO3","탄산수소나트륨":"NaHCO3" };
    for (const [k, f] of Object.entries(KO_FORM)) {
      if (q.includes(k)) tokens.push(f);
    }
    for (const tok of tokens) {
      if (!tok || /^(?:molar|mass|molecular|weight)$/i.test(tok)) continue;
      const res = parseFormulaMolarMass(tok, D);
      if (res) {
        const bd = res.parts.map(p => `${p.sym} ${p.n}개 × ${p.aw} = ${p.sub.toFixed(2)} (${(p.sub / res.mw * 100).toFixed(1)}%)`).join(", ");
        return {
          answered: true,
          method: "제1원리 IUPAC 몰질량 계산기 (v7)",
          answer: `**${res.formula}**의 표준 몰질량(분자량)은 **${res.mw.toFixed(2)} g/mol**입니다.\n• **원소별 구성:** ${bd}`,
          why: [`118원소 IUPAC 표준 원자량 테이블로부터 화학식 '${res.formula}'의 원자 수를 파싱해 합산했습니다.`],
          decisive_cause: `${res.formula} = ${res.mw.toFixed(2)} g/mol`,
          ignored_words: []
        };
      }
    }
  }

  // C. Element lookup & Multi-element Periodic Trend Comparison
  if (!ELEM_PROP_RE.test(q) && !/원소.*비교|주기율표\s*경향/.test(q)) return null;
  if (ORBITAL_COLLISION_RE.test(q) && !/(?:원자\s*량|원자\s*질량|원자\s*번호|전기\s*음성도|이온화\s*에너지|원자\s*반지름|전자\s*배치|원자가\s*전자)/.test(q)) return null;

  const els = extractElementsV7(q, D);
  if (!els.length) return null;

  if (els.length >= 2) {
    const metas = els.map(x => elemMeta(x.el));
    if (/전기\s*음성도|electronegativ/i.test(q)) {
      const valid = metas.filter(m => m.eneg != null).sort((a, b) => b.eneg - a.eneg);
      if (valid.length >= 2) {
        const ord = valid.map(m => `**${m.sym}(${m.eneg})**`).join(" > ");
        const samePer = valid.every(m => m.per === valid[0].per);
        const sameGrp = valid.every(m => m.grp === valid[0].grp);
        const whyTrend = samePer
          ? `모두 **${valid[0].per}주기** 원소로 전자껍질 수는 같지만 오른쪽으로 갈수록 **유효핵전하($Z_{\\text{eff}}$) 증가 → 원자 반지름 감소**로 결합 전자를 더 강하게 끌어당깁니다.`
          : sameGrp
          ? `모두 **${valid[0].grp}족** 원소로 위로 갈수록 **전자껍질 수($n$)가 적어 원자 반지름이 작으므로** 핵이 결합 전자를 더 강하게 당깁니다.`
          : `주기율표에서 **오른쪽 위로 갈수록** 유효핵전하 증가와 원자 반지름 감소가 맞물려 전기음성도가 커집니다.`;
        return {
          answered: true,
          method: "제1원리 주기성 비교·도출 (v7)",
          answer: `**전기음성도 순서 (큰 순):** ${ord}\n• **제1원리 근거:** ${whyTrend}`,
          why: [`Pauling 전기음성도 수치와 주기율표 위치(Zeff · 껍질 수)로부터 순위와 원인을 도출했습니다.`],
          decisive_cause: valid.map(m => m.sym).join(" > "),
          ignored_words: []
        };
      }
    }
    if (/원자\s*반지름|원자\s*크기|atomic\s*radius/i.test(q)) {
      const valid = metas.filter(m => m.rad != null).sort((a, b) => b.rad - a.rad);
      if (valid.length >= 2) {
        const ord = valid.map(m => `**${m.sym}(${m.rad} pm)**`).join(" > ");
        const samePer = valid.every(m => m.per === valid[0].per);
        const sameGrp = valid.every(m => m.grp === valid[0].grp);
        const whyTrend = sameGrp
          ? `모두 **${valid[0].grp}족**으로 아래로 갈수록 **전자껍질 수($n$)가 늘어나고 내부 가리움 효과가 커져** 원자 반지름이 커집니다.`
          : samePer
          ? `모두 **${valid[0].per}주기**로 껍질 수는 같지만 왼쪽일수록 **유효핵전하($Z_{\\text{eff}}$)가 작아** 전자구름이 덜 수축되어 반지름이 큽니다.`
          : `주기율표에서 **왼쪽 아래로 갈수록** 전자껍질 수가 많고 유효핵전하가 작아 원자 반지름이 커집니다.`;
        return {
          answered: true,
          method: "제1원리 주기성 비교·도출 (v7)",
          answer: `**원자 반지름 순서 (큰 순):** ${ord}\n• **제1원리 근거:** ${whyTrend}`,
          why: [`원자 반지름 데이터와 전자껍질 수(n)·유효핵전하(Zeff) 원리로 도출했습니다.`],
          decisive_cause: valid.map(m => m.sym).join(" > "),
          ignored_words: []
        };
      }
    }
    if (/이온화\s*에너지|ionization\s*energy/i.test(q)) {
      const valid = metas.filter(m => m.ie1 != null).sort((a, b) => b.ie1 - a.ie1);
      if (valid.length >= 2) {
        const syms = new Set(valid.map(m => m.sym));
        let anomaly = "";
        if (syms.has("N") && syms.has("O")) anomaly = "\n• **주기성 예외 주의 (N > O):** N($2p^3$)은 반채움으로 짝지음 반발이 없지만, O($2p^4$)는 한 $2p$ 오비탈에 전자쌍이 생겨 전자 간 반발 때문에 오히려 이온화 에너지가 낮아집니다.";
        if (syms.has("Be") && syms.has("B")) anomaly += "\n• **주기성 예외 주의 (Be > B):** B의 최외각 $2p^1$ 전자는 Be의 침투력이 큰 $2s^2$ 전자보다 에너지가 높아 더 쉽게 떨어집니다.";
        const ord = valid.map(m => `**${m.sym}(${m.ie1} kJ/mol)**`).join(" > ");
        return {
          answered: true,
          method: "제1원리 주기성 비교·도출 (v7)",
          answer: `**제1이온화 에너지 순서 (큰 순):** ${ord}\n• **제1원리 근거:** 일반적으로 **오른쪽 위로 갈수록** 유효핵전하가 커지고 반지름이 작아져 전자를 떼어내기 어렵습니다.${anomaly}`,
          why: [`제1이온화 에너지 수치 및 Zeff·오비탈 전자배치 원리로 도출했습니다.`],
          decisive_cause: valid.map(m => m.sym).join(" > "),
          ignored_words: []
        };
      }
    }
    if (/원자\s*량|원자\s*질량|무거|가벼/i.test(q)) {
      const sorted = [...metas].sort((a, b) => b.mass - a.mass);
      const ord = sorted.map(m => `**${m.sym}(${m.mass})**`).join(" > ");
      return {
        answered: true,
        method: "제1원리 원소 비교 (v7)",
        answer: `**표준 원자량 비교 (큰 순):** ${ord} (단위: g/mol 또는 amu)`,
        why: [`IUPAC 표준 원자량 테이블에서 직접 비교했습니다.`],
        decisive_cause: sorted.map(m => m.sym).join(" > "),
        ignored_words: []
      };
    }
  }

  const { el, charge } = els[0];
  const m = elemMeta(el);
  const cfg = electronConfig(m.Z, charge);
  const chStr = charge === 0 ? "" : (Math.abs(charge) === 1 ? (charge > 0 ? "+" : "-") : `${Math.abs(charge)}${charge > 0 ? "+" : "-"}`);
  const role = ORG_ROLES[m.sym] ? `\n• **유기화학 역할:** ${ORG_ROLES[m.sym]}` : "";

  if (/원자\s*량|원자\s*질량|질량수|atomic\s*(?:mass|weight)/i.test(q)) {
    return {
      answered: true,
      method: "제1원리 118원소 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, ${m.en})**의 표준 원자량은 **${m.mass} g/mol (amu)**입니다.\n• **기본 정보:** 원자번호 **${m.Z}번** · ${m.per}주기 ${m.grp}족 (${m.cls})${m.ve != null ? ` · 원자가 전자 **${m.ve}개**` : ""}${m.eneg != null ? ` · 전기음성도 **${m.eneg}**` : ""}${role}`,
      why: [`118원소 IUPAC 표준 테이블에서 ${m.ko}(${m.sym}, Z=${m.Z})의 원자량을 직접 조회했습니다.`],
      decisive_cause: `${m.sym} 원자량 = ${m.mass}`,
      ignored_words: []
    };
  }
  if (/전자\s*배치|오비탈\s*배치|electron\s*config|홀전자|상자기성|반자기성/i.test(q)) {
    const mag = cfg.unpaired > 0 ? `**상자기성** (홀전자 ${cfg.unpaired}개)` : `**반자기성** (홀전자 0개)`;
    const exNote = charge === 0 && cfg.isEx ? `\n• **아우프바우 예외:** 반채움($d^5$) 또는 완전채움($d^{10}$) 오비탈 안정화 때문에 전자가 재배치됩니다.` : "";
    const ionNote = charge > 0 ? `\n• **양이온 규칙:** 주양자수 $n$이 가장 큰 최외각 오비탈(예: $4s$)부터 전자가 먼저 제거됩니다.` : "";
    return {
      answered: true,
      method: "제1원리 오비탈 전자배치 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}${chStr}, Z=${m.Z}, 전자 ${cfg.eTotal}개)**의 바닥상태 전자배치:\n• **축약형:** \`${cfg.abbrev}\`\n• **전체형:** \`${cfg.full}\`\n• **자기성:** ${mag}${exNote}${ionNote}`,
      why: [`쌓음 원리(Aufbau)·파울리 배타 원리·훈트 규칙(및 전이금속 예외)으로 ${m.sym}${chStr} 전자배치를 계산했습니다.`],
      decisive_cause: `${m.sym}${chStr} = ${cfg.abbrev}`,
      ignored_words: []
    };
  }
  if (/전기\s*음성도|electronegativ/i.test(q)) {
    const v = m.eneg != null ? `**${m.eneg}** (Pauling 척도)` : `비활성 기체/초중원소로 일반 Pauling 값이 정의되지 않습니다`;
    return {
      answered: true,
      method: "제1원리 118원소 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, ${m.per}주기 ${m.grp}족)**의 전기음성도는 ${v}입니다.\n• **비교 기준:** F(3.98) > O(3.44) > Cl(3.16) > N(3.04) > Br(2.96) > I(2.66) > S(2.58) > C(2.55) > H(2.20).${role}`,
      why: [`118원소 Pauling 전기음성도 테이블에서 ${m.sym}을 직접 조회했습니다.`],
      decisive_cause: `${m.sym} EN = ${m.eneg}`,
      ignored_words: []
    };
  }
  if (/이온화\s*에너지|ionization\s*energy/i.test(q)) {
    if (m.ie1 == null) return null;
    return {
      answered: true,
      method: "제1원리 118원소 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, Z=${m.Z})**의 제1이온화 에너지($IE_1$)는 **${m.ie1} kJ/mol**입니다.\n• **위치·배치:** ${m.per}주기 ${m.grp}족 · \`${cfg.abbrev}\` (같은 주기 오른쪽 ↑, 같은 족 아래 ↓).`,
      why: [`118원소 데이터베이스에서 ${m.sym}의 제1이온화 에너지를 조회했습니다.`],
      decisive_cause: `${m.sym} IE1 = ${m.ie1} kJ/mol`,
      ignored_words: []
    };
  }
  if (/원자\s*반지름|원자\s*크기|atomic\s*radius/i.test(q)) {
    if (m.rad == null) return null;
    return {
      answered: true,
      method: "제1원리 118원소 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, Z=${m.Z})**의 원자 반지름은 약 **${m.rad} pm**입니다.\n• **원리:** ${m.per}주기 ${m.grp}족으로 전자껍질 ${m.per}개를 가지며, 같은 주기 오른쪽일수록 $Z_{\\text{eff}}$ 증가로 작아지고 같은 족 아래일수록 껍질 증가로 커집니다.`,
      why: [`118원소 데이터베이스에서 ${m.sym}의 원자 반지름을 조회했습니다.`],
      decisive_cause: `${m.sym} 반지름 = ${m.rad} pm`,
      ignored_words: []
    };
  }
  if (/원자가\s*전자|최외각\s*전자|valence\s*electron|결합\s*(?:수|몇\s*개)|비공유\s*전자쌍\s*몇/i.test(q)) {
    const oct = m.per === 1 ? "1주기(듀엣 규칙, 최대 2전자)" : m.per === 2 ? "2주기(엄격한 8전자 옥텟, 확장 불가)" : `${m.per}주기(옥텟 기본 + 조건에 따라 10–12전자 확장 옥텟 가능)`;
    return {
      answered: true,
      method: "제1원리 원자가·옥텟 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, ${m.per}주기 ${m.grp}족)** — ${m.ve != null ? `원자가 전자 **${m.ve}개**` : "전이금속(가변 원자가)"}${m.bonds != null ? `, 중성 분자 기준 보통 **공유결합 ${m.bonds}개 · 비공유 전자쌍 ${m.lp}쌍**` : ""}\n• **전자배치:** \`${cfg.abbrev}\`\n• **옥텟 한계:** ${oct}${role}`,
      why: [`주기율표 족·주기(${m.per}주기 ${m.grp}족)와 옥텟 규칙으로부터 원자가 전자·결합 수·비공유 전자쌍을 도출했습니다.`],
      decisive_cause: `${m.sym} 원자가전자=${m.ve}, 결합=${m.bonds}, LP=${m.lp}`,
      ignored_words: []
    };
  }
  if (/원자\s*번호|양성자\s*수|atomic\s*number|원소\s*기호|몇\s*족|몇\s*주기|주기\s*와\s*족|금속|비금속|준금속/i.test(q)) {
    return {
      answered: true,
      method: "제1원리 118원소 엔진 (v7)",
      answer: `**${m.ko} (${m.sym}, ${m.en})** — 원자번호 **${m.Z}번** (양성자 ${m.Z}개) · **${m.per}주기 ${m.grp}족** · **${m.cls}**\n• **핵심 물성:** 표준 원자량 **${m.mass} g/mol**${m.eneg != null ? ` · 전기음성도 **${m.eneg}**` : ""}${m.ve != null ? ` · 원자가 전자 **${m.ve}개**` : ""}\n• **전자배치:** \`${cfg.abbrev}\`${role}`,
      why: [`118원소 주기율표에서 ${m.ko}(${m.sym}, Z=${m.Z})의 위치·분류·물성을 직접 도출했습니다.`],
      decisive_cause: `${m.sym} (Z=${m.Z}, ${m.per}주기 ${m.grp}족)`,
      ignored_words: []
    };
  }
  return null;
}

function findCausalPaths(D, srcId, dstId, maxDepth = 5) {
  if (srcId === dstId) return [];
  const results = [];
  const q = [[srcId, [], 1, 3, new Set([srcId])]];
  let bestLen = maxDepth + 1;
  while (q.length) {
    const [cur, path, sign, minW, vis] = q.shift();
    if (path.length >= bestLen) continue;
    for (const edge of (D.adj.get(cur) || [])) {
      if (vis.has(edge.to)) continue;
      const np = [...path, edge];
      const ns = sign * edge.sign;
      const nw = Math.min(minW, edge.w);
      if (edge.to === dstId) {
        results.push({ path: np, sign: ns, minW: nw, len: np.length });
        if (np.length < bestLen) bestLen = np.length;
      } else if (np.length < maxDepth && np.length < bestLen) {
        const nv = new Set(vis); nv.add(edge.to);
        q.push([edge.to, np, ns, nw, nv]);
      }
    }
  }
  results.sort((a, b) => a.len - b.len || b.minW - a.minW);
  return results;
}

function detectCausalConcepts(q, D) {
  const hits = [];
  for (const node of D.nodeList) {
    const m = node.re.exec(q);
    if (m) hits.push({ id: node.id, node, pos: m.index, len: m[0].length });
  }
  hits.sort((a, b) => a.pos - b.pos || b.len - a.len);
  return hits;
}

function formatCausalAnswer(D, srcId, dstId, bestRes, allIds) {
  const S = D.nodes[srcId], T = D.nodes[dstId];
  const dirWord = bestRes.sign > 0 ? "높아지거나 강해집니다 (증가·유리)" : "낮아지거나 약해집니다 (감소·불리)";
  const chainNames = [S.ko, ...bestRes.path.map(e => D.nodes[e.to].ko)].join(" → ");
  const steps = bestRes.path.map((e, i) => `${i + 1}. **${D.nodes[e.from].ko} → ${D.nodes[e.to].ko} (${e.sign > 0 ? "+" : "−"}):** ${e.why}`).join("\n");
  let contrast = "";
  if (allIds.includes("hyb_sp") && (allIds.includes("hyb_sp3") || allIds.includes("hyb_sp2"))) {
    contrast = `\n• **혼성별 정량 비교:** **sp (50% s-성격, 말단 알카인 pKa ≈ 25)** > **sp² (33.3% s-성격, 알켄 pKa ≈ 44)** > **sp³ (25% s-성격, 알케인 pKa ≈ 50)**`;
  }
  const answer = [
    `**결론:** **${S.ko}** 요인이 커질수록 **${T.ko}**은(는) **${dirWord}.**`,
    `• **제1원리 인과 사슬 (${bestRes.len}단계):** ${chainNames}`,
    steps,
    `• **핵심 수치·기준:** ${T.metric}${contrast}`,
    `• **대표 예시:** ${S.ex || T.ex}`
  ].join("\n");
  return {
    answered: true,
    method: `제1원리 다단계 인과 도출 (${bestRes.len}-hop, v7)`,
    answer,
    why: [`인과 지식 그래프에서 ${chainNames} (${bestRes.len}단계) 경로를 증명했습니다.`],
    decisive_cause: chainNames,
    ignored_words: []
  };
}

function solveCausalDerivationV7(q, D, allowSingleFallback = false) {
  if (/(?:->|→|⇒)/.test(q)) return null;
  if (/\d+(?:\.\d+)?\s*(?:mL|mol\b|M\b|g\b|kJ|kcal|ppm|cm-?1|cm⁻¹|°C|K\b|atm|V\b)/i.test(q)) return null;
  if (/[A-Z][A-Za-z0-9()=#\[\]]{4,}/.test(q) && /\+/.test(q)) return null;

  for (const rule of D.competing) {
    if (rule.re.test(q)) {
      return {
        answered: true,
        method: "제1원리 상충 요인 판정 (v7)",
        answer: rule.ans,
        why: [`상충하는 물리유기·주기성 원리를 우선순위 기준으로 분해해 도출했습니다: ${rule.title}`],
        decisive_cause: rule.title,
        ignored_words: []
      };
    }
  }

  const hits = detectCausalConcepts(q, D);
  if (!hits.length) return null;

  const isCausalAsk = /(?:왜|이유|까닭|원인|어째서|때문|어떻게\s*(?:변|되|돼|달라|영향)|영향|관계|보다\s*더|더\s*(?:강|센|세|크|큰|높|낮|약|빠|느|안정|불안정|짧|길)|커지면|작아지면|늘어|줄어|높아지면|낮아지면|길어지면|많아지면|차이|비교)/i.test(q);

  if (hits.length >= 2 && isCausalAsk) {
    const ids = hits.map(h => h.id);
    const hybs = ids.filter(id => id.startsWith("hyb_"));
    const targets = ids.filter(id => !id.startsWith("hyb_"));
    if (hybs.length >= 1 && targets.length >= 1) {
      const primaryHyb = hybs.includes("hyb_sp") ? "hyb_sp" : hybs.includes("hyb_sp2") ? "hyb_sp2" : hybs[0];
      const targetId = targets[targets.length - 1];
      const paths = findCausalPaths(D, primaryHyb, targetId, 5);
      if (paths.length) return formatCausalAnswer(D, primaryHyb, targetId, paths[0], hybs);
    }

    let best = null;
    for (let i = 0; i < ids.length; i++) {
      for (let j = 0; j < ids.length; j++) {
        if (i === j) continue;
        const paths = findCausalPaths(D, ids[i], ids[j], 5);
        if (!paths.length) continue;
        const cand = { src: ids[i], dst: ids[j], res: paths[0], orderBonus: i < j ? 0.5 : 0 };
        if (!best || (cand.res.len - cand.orderBonus) < (best.res.len - best.orderBonus) || (cand.res.len === best.res.len && cand.res.minW > best.res.minW)) {
          best = cand;
        }
      }
    }
    if (best) {
      const allPaths = findCausalPaths(D, best.src, best.dst, 4);
      const posP = allPaths.find(p => p.sign > 0);
      const negP = allPaths.find(p => p.sign < 0);
      if (posP && negP) {
        const S = D.nodes[best.src], T = D.nodes[best.dst];
        const fmt = p => p.path.map((e, k) => `  ${k+1}) **${D.nodes[e.from].ko} → ${D.nodes[e.to].ko}:** ${e.why}`).join("\n");
        return {
          answered: true,
          method: "제1원리 다중경로 인과 도출 (v7)",
          answer: `**${S.ko}이(가) ${T.ko}에 미치는 영향 (상충 경로 분석)**\n• **증가(+) 경로:**\n${fmt(posP)}\n• **감소(−) 경로:**\n${fmt(negP)}\n• **핵심 지표:** ${S.metric} | ${T.metric}`,
          why: [`인과 지식 그래프에서 ${S.ko} → ${T.ko}의 양(+)·음(−) 경로를 모두 추적했습니다.`],
          decisive_cause: `${S.ko} ⇄ ${T.ko} (상충 요인)`,
          ignored_words: []
        };
      }
      return formatCausalAnswer(D, best.src, best.dst, best.res, ids);
    }
  }

  if (allowSingleFallback && hits.length >= 1) {
    const N = D.nodes[hits[0].id];
    const up = (D.revAdj.get(N.id) || []).slice(0, 3).map(e => `**${D.nodes[e.from].ko}** (${e.sign > 0 ? "증가/유리" : "감소/불리"}: ${e.why})`);
    const dn = (D.adj.get(N.id) || []).slice(0, 3).map(e => `**${D.nodes[e.to].ko}** (${e.sign > 0 ? "증가/유리" : "감소/불리"}: ${e.why})`);
    const lines = [
      `**${N.ko} (${N.en})** — ${N.dom}`,
      `• **핵심 원리:** ${N.def}`,
      `• **정량 기준:** ${N.metric}`
    ];
    if (up.length) lines.push(`• **원인 요인 (무엇이 결정하나):**\n  - ${up.join("\n  - ")}`);
    if (dn.length) lines.push(`• **결과 영향 (무엇을 바꾸나):**\n  - ${dn.join("\n  - ")}`);
    if (N.ex) lines.push(`• **대표 예시:** ${N.ex}`);
    return {
      answered: true,
      method: "제1원리 개념 그래프 종합 (v7)",
      answer: lines.join("\n"),
      why: [`인과 지식 그래프에서 '${N.ko}'의 정의·원인·결과·정량 기준을 구조화해 도출했습니다.`],
      decisive_cause: N.ko,
      ignored_words: []
    };
  }

  return null;
}

function cleanMojibakeAndState(res) {
  if (!res || typeof res !== "object") return res;
  const fix = s => typeof s === "string" ? s.replace(/ð\u009f\u0092¡/g, "💡").replace(/ðŸ’¡/g, "💡") : s;
  if (typeof res.answer === "string") res.answer = fix(res.answer);
  if (res.state && typeof res.state === "object") {
    res.state.lastAnswerHead = fix(res.state.lastAnswerHead);
    res.state.lastAnswerFull = fix(res.state.lastAnswerFull);
    if (Array.isArray(res.state.activeMolecules)) {
      res.state.activeMolecules = res.state.activeMolecules.filter(m => !/^(?:sp|sp2|sp3|s|p|d|f|sn1|sn2|e1|e2)$/i.test(String(m && m.name || "")));
    }
    res.session_state = JSON.stringify(res.state);
  }
  return res;
}

export function solveFirstPrinciplesV7(question, sessionState = null, allowSingleFallback = false) {
  const q = String(question || "").trim();
  if (!q) return null;
  if (OFF_TOPIC_RE.test(q)) return null;
  const hm = q.match(FAKE_HYPHEN_RE);
  if (hm && !KNOWN_HYPHEN_RE.test(hm[1])) return null;

  const D = loadV7Data();
  if (!allowSingleFallback) {
    const rElem = solveElementAndFormulaV7(q, D);
    if (rElem) return rElem;
    const rCausal = solveCausalDerivationV7(q, D, false);
    if (rCausal) return rCausal;
    return null;
  }
  return solveCausalDerivationV7(q, D, true);
}

export function installConceptDerivationV7(engine) {
  if (!engine || !Array.isArray(engine.LIST)) {
    throw new Error("Invalid ochem-mcp engine object");
  }
  const askTool = engine.LIST.find(t => t && t.name === "ask_offline");
  if (!askTool || typeof askTool.run !== "function") {
    throw new Error("ask_offline tool not found in engine.LIST");
  }
  if (askTool.__v7Installed) return engine;

  const origRun = askTool.run;
  askTool.run = function(args) {
    const q = String((args && args.question) || "").trim();
    let prevState = null;
    if (args && args.session_state) {
      try { prevState = typeof args.session_state === "string" ? JSON.parse(args.session_state) : args.session_state; } catch { prevState = null; }
    }

    const pre = solveFirstPrinciplesV7(q, prevState, false);
    if (pre && pre.answered) {
      const st = {
        turn: (prevState && prevState.turn ? prevState.turn : 0) + 1,
        primaryEntity: pre.decisive_cause || (prevState ? prevState.primaryEntity : null),
        prevPrimaryEntity: prevState ? prevState.primaryEntity : null,
        activeElements: prevState && Array.isArray(prevState.activeElements) ? prevState.activeElements : [],
        activeMolecules: prevState && Array.isArray(prevState.activeMolecules) ? prevState.activeMolecules : [],
        activeReagent: null,
        activeIntent: "first_principles_v7",
        excludedEntities: [],
        lastQuestion: q,
        lastAnswerHead: String(pre.answer || "").slice(0, 100),
        lastAnswerFull: String(pre.answer || "").slice(0, 700)
      };
      pre.state = st;
      pre.session_state = JSON.stringify(st);
      return cleanMojibakeAndState(pre);
    }

    const orig = cleanMojibakeAndState(origRun(args));

    if (orig && orig.answered === false && !OFF_TOPIC_RE.test(q)) {
      const hm = q.match(FAKE_HYPHEN_RE);
      if (!(hm && !KNOWN_HYPHEN_RE.test(hm[1]))) {
        const post = solveFirstPrinciplesV7(q, prevState, true);
        if (post && post.answered) {
          post.state = orig.state || { turn: 1, lastQuestion: q };
          post.state.lastAnswerHead = String(post.answer || "").slice(0, 100);
          post.state.lastAnswerFull = String(post.answer || "").slice(0, 700);
          post.session_state = JSON.stringify(post.state);
          return cleanMojibakeAndState(post);
        }
      }
    }

    return orig;
  };
  askTool.__v7Installed = true;
  return engine;
}

export function verifyV7Integrity() {
  const D = loadV7Data();
  const errors = [];
  if (D.raw.E.length !== 118) errors.push("Expected 118 elements, got " + D.raw.E.length);
  for (const [u, v, sgn, w] of D.raw.G) {
    if (!D.nodes[u]) errors.push("Missing node: " + u);
    if (!D.nodes[v]) errors.push("Missing node: " + v);
    if (sgn !== 1 && sgn !== -1) errors.push("Bad sign: " + u + "->" + v);
    if (w < 1 || w > 3) errors.push("Bad weight: " + u + "->" + v);
  }
  return {
    ok: errors.length === 0,
    elements: D.raw.E.length,
    nodes: D.nodeList.length,
    edges: D.raw.G.length,
    competingRules: D.competing.length,
    errors
  };
}
