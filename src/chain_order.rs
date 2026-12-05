//! Fixed candidate ordering for the GNU libstdc++ MCScanX reference profile.
//!
//! C++ does not specify the order of equivalent elements in `std::sort`.
//! Chain extraction consumes candidates in that order, so replacing it with a
//! stable sort can change the selected anchors. This safe implementation fixes
//! the introsort permutation (median-of-three, partition exchanges, threshold
//! 16, heap fallback) instead of depending on Rust's changing sort internals.
//! The validation probes compare complete permutations with the C++ library.

/// Order candidates using the fixed reference profile. `before` must be a
/// strict weak ordering; equal keys deliberately have no additional tie key.
pub(crate) fn reference_sort<T: Copy, F: Fn(&T, &T) -> bool>(items: &mut [T], before: F) {
    if items.len() < 2 {
        return;
    }
    let depth = 2 * (usize::BITS - 1 - items.len().leading_zeros()) as usize;
    partition_runs(items, depth, &before);
    // Completing all short runs with insertion preserves their equal-key order.
    for pos in 1..items.len() {
        let value = items[pos];
        let mut slot = pos;
        while slot > 0 && before(&value, &items[slot - 1]) {
            items[slot] = items[slot - 1];
            slot -= 1;
        }
        items[slot] = value;
    }
}

fn partition_runs<T: Copy, F: Fn(&T, &T) -> bool>(mut items: &mut [T], mut depth: usize, before: &F) {
    while items.len() > 16 {
        if depth == 0 {
            reference_heap_sort(items, before);
            return;
        }
        depth -= 1;
        let middle = items.len() / 2;
        let last = items.len() - 1;
        let candidates = [1, middle, last];
        let [a, b, c] = candidates;
        let pivot_index = if before(&items[a], &items[b]) {
            if before(&items[b], &items[c]) { b }
            else if before(&items[a], &items[c]) { c }
            else { a }
        } else if before(&items[a], &items[c]) { a }
        else if before(&items[b], &items[c]) { c }
        else { b };
        items.swap(0, pivot_index);
        let pivot = items[0];
        let (mut left, mut right) = (1, items.len());
        let split = loop {
            while before(&items[left], &pivot) { left += 1; }
            right -= 1;
            while before(&pivot, &items[right]) { right -= 1; }
            if left >= right { break left; }
            items.swap(left, right);
            left += 1;
        };
        let (lower, upper) = items.split_at_mut(split);
        partition_runs(upper, depth, before);
        items = lower;
    }
}

// A hole-based heap keeps the reference's choice of the right child on ties.
fn fill_heap_hole<T: Copy, F: Fn(&T, &T) -> bool>(items: &mut [T], start: usize, value: T, before: &F) {
    let mut slot = start;
    while slot * 2 + 2 < items.len() {
        let right = slot * 2 + 2;
        let child = if before(&items[right], &items[right - 1]) { right - 1 } else { right };
        items[slot] = items[child];
        slot = child;
    }
    let left = slot * 2 + 1;
    if left < items.len() {
        items[slot] = items[left];
        slot = left;
    }
    while slot > start {
        let parent = (slot - 1) / 2;
        if !before(&items[parent], &value) { break; }
        items[slot] = items[parent];
        slot = parent;
    }
    items[slot] = value;
}

pub(crate) fn reference_heap_sort<T: Copy, F: Fn(&T, &T) -> bool>(items: &mut [T], before: &F) {
    if items.len() < 2 { return; }
    for parent in (0..=(items.len() - 2) / 2).rev() {
        fill_heap_hole(items, parent, items[parent], before);
    }
    for end in (1..items.len()).rev() {
        let value = items[end];
        items[end] = items[0];
        fill_heap_hole(&mut items[..end], 0, value, before);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equal_candidates_do_not_silently_use_a_stable_sort() {
        let mut ids: Vec<_> = (0..17).collect();
        reference_sort(&mut ids, |_, _| false);
        assert_eq!(ids, vec![8, 16, 15, 14, 13, 12, 11, 10, 9, 0, 7, 6, 5, 4, 3, 2, 1]);
    }

    #[test]
    fn ordering_preserves_every_candidate_with_duplicate_keys() {
        for size in [0, 1, 2, 15, 16, 17, 31, 32, 127, 1024] {
            let input: Vec<_> = (0..size).map(|id| ((id * 17 + 3) % 7, id)).collect();
            for heap in [false, true] {
                let mut values = input.clone();
                let before = |a: &(usize, usize), b: &(usize, usize)| a.0 > b.0;
                if heap { reference_heap_sort(&mut values, &before); }
                else { reference_sort(&mut values, before); }
                assert!(values.windows(2).all(|pair| pair[0].0 >= pair[1].0));
                values.sort_by_key(|item| item.1);
                assert_eq!(values, input);
            }
        }
    }
}
